"""P1.3 G2. Replay seed 81's logged orders through the production simulator.

Run from topology_study with PYTHONPATH=$PWD. This checks the measurement
mechanism, exogenous trajectories and initial conditions on each policy's
own orders. It neither re-solves the orders nor expects equal realised states.
"""
import argparse
import hashlib
import json
import re
import sys
from unittest.mock import patch

import numpy as np
from experiments.node_miqp.diagnostics import day_replay as dr
from ptid.runs import households as hh, node_study as ns, probe_cert as pc

CASES = ("A2p", "M2p")
RULES = ("RAND-H", "RAND-F", "EXC")
CHANNELS = ("P", "Q", "V", "V0", "Ppcc", "Qpcc")
START = 120
END = START + 24


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def equal(name, got, want):
    a, b = np.asarray(got), np.asarray(want)
    require(a.shape == b.shape, f"{name}: shapes {a.shape} and {b.shape}")
    require(np.isfinite(a).all() and np.isfinite(b).all(), f"{name}: nonfinite")
    if not np.array_equal(a, b):
        idx = tuple(np.argwhere(a != b)[0])
        raise ValueError(f"{name} at {idx}: {a[idx]} != {b[idx]}")


def digest(fields):
    out = hashlib.sha256()
    for k, a in sorted(fields.items()):
        a = np.ascontiguousarray(a)
        out.update(repr((k, a.shape, a.dtype.str)).encode())
        out.update(a.tobytes())
    return out.hexdigest()


def gains(b):
    return (b.p_gain, b.q_gain, b.v_gain, b.v0_gain, *b.pcc_gain)


def replay(row):
    split = row["splits"]["1"]
    require(len(split["days"]) == 1 and split["hours"] == END, "expected a 5+1 day")
    log = split["days"][0]["hourly"]
    require([e["hour"] for e in log] == list(range(24)), "incomplete/duplicate hours")
    switch = split["switches"]
    kind = hh.kind_of(switch)
    f = dr.case(row, END, dr.mc.pf_of(split))
    require(kind in ("menus", "battery"), "wrong participant model")
    if f.der:
        require(kind == "battery" and switch["world"]["battery_world"]["version"] == 2
                and switch["cap"]["version"] in (2, 3), "M needs battery 2 and cap 2 or 3")

    sim = ns.Simulator(f)
    history = sim.hours(0, START)
    base = sim.meters.base
    # a screened real feeder (ptid.runs.screened_case, 2026-12-26) reads the unscreened feeder's meters at its own customers
    wide, at, stream = f, slice(None), f.seed
    if hasattr(f, "unscreened"):
        from ptid.runs import screened_case as SC
        wide, at = f.unscreened(), np.array(SC.kept(f.base))
        stream = SC.STREAM[f.physical] or f.seed
    gain_key = [ns.SEED, f.seed, wide.blocks, wide.per]
    reference = ns.physics.Meters(wide.n, gain_key, v_noise=f.v_noise)
    fields = {}
    for channel, g, ref in zip(CHANNELS, gains(base), gains(reference)):
        equal("gain/" + channel, g, ref)
        fields["gain/" + channel] = np.array(g)
    for name in ("pq_noise", "v_noise"):
        equal(name, getattr(base, name), getattr(reference, name))
        fields[name] = np.array(getattr(base, name))

    rows = slice(0, 4 * END)
    demand, v0 = f.demand()
    equal("PCC source", sim.v0[rows], v0[rows])
    fields.update(demand_kw=demand[rows] * ns.BASE_KW, p_passive=sim.p[rows].copy(),
                  q=sim.q[rows].copy(), v0=v0[rows].copy())
    fields.update({"history/" + k: v.copy() for k, v in history.items()})
    real_world = hh.world
    deliveries, readings, true_hourly = [], [], {}

    def observe_world(*args, **kwargs):
        w = real_world(*args, **kwargs)
        if f.der:
            require(isinstance(w, hh.Microgrids), "missing microgrid state")
            fields.update(soc=w.soc.copy(), pv_kw=fields["demand_kw"] - w.B.pre[rows],
                          battery_kw=w.B.bat.copy(), battery_kwh=w.B.kwh.copy(),
                          microgrid=w.B.is_mg.copy(), pre_kw=w.B.pre[rows].copy())
        else:
            require(isinstance(w, hh.Households), "missing household state")
            fields.update(kind=w.kind.copy(), auth=w.auth.copy(), soc=w.S.copy(),
                          deferred=w.e.copy(), pv_kw=np.zeros_like(fields["demand_kw"]))
        deliver = w.deliver

        def check_delivery(h, u):
            require(h == len(deliveries), f"unexpected delivery hour {h}")
            result = deliver(h, u)
            d, logged = result[2], log[h]["delivery"]
            for name in ("kwh_accepted", "kwh_delivered", "settled"):
                # Pre-OF A logs can round settlement to 0.001 CNY.
                ok = logged[name] == d[name] or (
                    name == "settled" and not f.der and logged[name] == round(d[name], 3))
                require(ok, f"h={h} {name}: replay {d[name]} vs log {logged[name]}")
            deliveries.append(h)
            return result
        w.deliver = check_delivery
        return w

    actual_read = sim.meters.read
    make_rng = np.random.default_rng

    def observe_read(h, p, q, v, v0, s):
        require(h == START + len(readings) and len(p) == 1, f"unexpected read at {h}")
        key = [ns.SEED, 4, stream, wide.n, h]
        draws, keys = [], []

        class RecordingGenerator:
            def __init__(self, seed):
                equal(f"h={h} stream", seed, key)
                keys.append(seed)
                self.rng = make_rng(seed)

            def normal(self, *args, **kwargs):
                sample = self.rng.normal(*args, **kwargs)
                draws.append(np.array(sample, copy=True))
                return sample

        # Scope is one synchronous read in this single-process checker. Only
        # the original draw is returned. Verification uses a different RNG.
        with patch.object(ns.np.random, "default_rng", RecordingGenerator):
            observed = actual_read(h, p, q, v, v0, s)
        require(len(keys) == 1 and len(draws) == 6, f"h={h}: wrong stream/draw count")
        independent = make_rng(key)
        raw = (p, q, v, v0, s.real, s.imag)
        rebuilt = {}
        for i, name in enumerate(CHANNELS):
            k = f"{h}/{name}"
            z = draws[i]
            equal("draw/" + k, z, independent.normal(size=wide.n if i < 3 else ()))
            sd = base.v_noise if name in ("V", "V0") else base.pq_noise
            rel = sd * z
            g = gains(base)[i]
            fields["draw/" + k] = z
            fields["noise/" + k] = rel
            fields["relative/" + k] = g + rel
            true_hourly[k] = raw[i].copy()
            # Match the actual floating-point operation order. Division by
            # the true value would be ill-conditioned at low power.
            rebuilt[name] = raw[i] * (1 + g[at] + rel[at]) if i < 3 else raw[i] * (1 + g + rel)
        rebuilt["V0sq"] = rebuilt.pop("V0") ** 2
        rebuilt["Y"] = rebuilt["V0sq"][:, None] - rebuilt.pop("V") ** 2
        require(observed.keys() == rebuilt.keys(), "changed measurement fields")
        for name, arr in observed.items():
            equal(f"read/{h}/{name}", arr, rebuilt[name])
        readings.append(h)
        return observed

    with patch.object(hh, "world", observe_world), patch.object(sim.meters, "read", observe_read):
        data = pc.rebuild_day(f, sim, history, START, log, kind)
    require(readings == list(range(START, END)) and deliveries == list(range(24)), "missing hours")
    for k, a in data.items():
        require(len(a) == END and np.isfinite(a).all(), f"{k}: invalid data")
    return fields, digest(true_hourly), digest(data)


def records(paths, prop=False):
    out = {}
    for path in paths:
        rows = ns.read_rows(path)
        require(rows, f"empty file: {path}")
        for r in rows:
            m = re.fullmatch(r"main_edp_dev_(A2p|M2p)_0_n[0-9]+_s81", r["feeder"])
            if not m:
                continue
            split = r["splits"]["1"]
            base = split.get("baseline")
            if prop:
                require(dr.plan_row_problem(r, 1) is None, "invalid PROP row")
                arm = "PROP"
            else:
                require(base and base.get("rule") in RULES and base.get("rep") == 1
                        and base.get("basis") == "settled", "expected a registered rep-1 baseline")
                arm = base["rule"]
                require(arm == "EXC" or base.get("fill") == "repair", "RAND fill mismatch")
            key = m.group(1), arm
            require(key not in out, f"duplicate {key}")
            out[key] = r
    expected = {(c, a) for c in CASES for a in (("PROP",) if prop else RULES)}
    require(set(out) == expected, f"missing or extra rows: {set(out) ^ expected}")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prop", required=True)
    parser.add_argument("--days", nargs="+", required=True)
    args = parser.parse_args()
    rows = {**records([args.prop], True), **records(args.days)}
    for case in CASES:
        prop = rows[case, "PROP"]
        for arm in ("PROP", *RULES):
            row = rows[case, arm]
            print(f"G2 replay {row['feeder']} {arm}", flush=True)
            require(row["feeder"] == prop["feeder"] and row["budget"] == prop["budget"]
                    and row["splits"]["1"]["start"]["tree"] == prop["splits"]["1"]["start"]["tree"],
                    "feeder, budget or initial tree mismatch")
            fields, true_hash, read_hash = replay(row)
            if arm == "PROP":
                expected = fields
            else:
                require(fields.keys() == expected.keys(), f"fields differ for {arm}")
                for name in fields:
                    equal(f"{case}/{arm}/{name}", fields[name], expected[name])
            print(json.dumps(dict(case=case, arm=arm, hours=24, channels=CHANNELS,
                                  matched_fields=len(fields), matched_sha256=digest(fields),
                                  own_true_sha256=true_hash, own_read_sha256=read_hash)), flush=True)
    print("G2 PASSED: 2 cases x 4 policies x 24 hours, six channels, gains, "
          "relative errors, inputs and initial states matched exactly.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"G2 FAILED: {exc}", file=sys.stderr, flush=True)
        raise
