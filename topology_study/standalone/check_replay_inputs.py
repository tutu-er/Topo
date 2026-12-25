"""python check_replay_inputs.py STARTS

Check the inputs to check_equivalence.py --e2e in separate Python processes. Both paths build
the passive observations from their own data files. Stop at probe_day before any probing or
optimization. This checks the replay inputs only, not the day, DUAL or the certificates.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

import check_equivalence as eq


class AtProbeDay(Exception):
    """Stop check 9 at the first call to probe_day."""


def capture(starts, side):
    if side == "topo":
        from topo.method import model
        from topo.runs import node_probe, node_probe2, probe_cert, probe_order_exact
        run = eq.e2e_mine
    else:
        from ptid.method import model
        from ptid.runs import node_probe, node_probe2, probe_cert, probe_order_exact
        run = eq.e2e_study

    def stop(f, sim, data, tree, first_hour, seconds, attached, world=None):
        shapes = {k: (first_hour, f.n) for k in ("P", "Q", "Y")}
        shapes.update({k: (first_hour,) for k in ("V0sq", "Ppcc", "Qpcc")})
        if {k: a.shape for k, a in data.items()} != shapes:
            raise AssertionError(f"{f.name}: unexpected passive observations")
        if first_hour != 24*eq.AM_PASSIVE or model.ETA_HOURS != first_hour or attached:
            raise AssertionError(f"{f.name}: wrong passive window or attached questions")
        budget = [probe_order_exact.HOMES, *node_probe2.CAPS[node_probe2.ARM], node_probe.PS.psi*node_probe.M]
        raise AtProbeDay(eq.plain(dict(feeder=f.name, tree=tree, pf=f.pf, budget=budget, shapes=shapes,
                                       dtype={k: a.dtype.str for k, a in data.items()}, sha256=eq.digest(data))))

    rows = {}
    for case in eq.E2E_CASES:
        try:
            with patch.object(probe_cert, "probe_day", stop):
                run(starts, case)
        except AtProbeDay as hit:
            rows[case] = hit.args[0]
        else:
            raise AssertionError(f"{side} {case}: probe_day was not reached")
    return rows


def child(starts, side):
    # Match check_equivalence.study's imports and penalty settings on the study side.
    env = os.environ.copy()
    if side == "ptid":
        env.update(PYTHONPATH=os.pathsep.join(map(str, (eq.HERE.parent, eq.HERE, eq.DIAG))), PTID_PENALTY="p2")
        env.pop("PTID_ETA_HOURS", None)
        env.pop("PTID_P_S", None)
    cmd = [sys.executable, "-B", str(Path(__file__).resolve()), str(starts), "--side", side]
    result = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, text=True)
    if result.returncode:
        raise SystemExit(f"{side}: input capture failed")
    return json.loads(result.stdout.splitlines()[-1])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("starts", metavar="STARTS", type=Path)
    parser.add_argument("--side", choices=("topo", "ptid"), help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.side:
        print(json.dumps(capture(args.starts, args.side)))
        return
    if not eq.SRC.is_dir() or not eq.DIAG.is_dir():
        parser.error("comparison requires the study's ptid/ and experiments/ beside standalone/")
    print(f"probe_day inputs only (no hourly loop or optimization). STARTS SHA256 "
          f"{hashlib.sha256(args.starts.read_bytes()).hexdigest()}", flush=True)
    mine, study = child(args.starts, "topo"), child(args.starts, "ptid")
    for case in eq.E2E_CASES:
        record = mine[case]
        start = eq.e2e_row(args.starts, case)["splits"]["1"]["start"]
        bad = eq.differ(record, study[case]) + eq.differ(record["tree"], start["tree"], "stored tree")
        if bad:
            raise SystemExit(f"[FAIL] {case}: " + "; ".join(bad[:4]))
        hours, meters = record["shapes"]["P"]
        print(f"[ok] {case}: {hours} h x {meters} meters, 6 arrays identical (shape, dtype, SHA256), "
              f"{len(record['tree'])} start lines match, budget {record['budget']}")


if __name__ == "__main__":
    eq.comparison_threads()
    main()
