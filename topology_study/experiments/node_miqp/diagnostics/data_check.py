"""How the cases' data are generated, and whether the runs that are compared see the same data (the user, 2026-12-03:
"why are there differences in data? we propose mostly 8 + 0 and 7 + 1, check how the data are generated; check the data
in standalone"; then: "whenever we need a specific length of data, on the same seed, we should have the same data;
mainly 7 + 1 and 8 + 0, or fewer days"). For seed 81, draw 0, every layout:
  1. the data files: the study's (outputs/topology_study/edp_profiles.npz, data_external/pvgis_oviedo_2019) against
     standalone/data, byte for byte;
  2. x + 1 against (x + 1) + 0 for 2, 4, 6 and 8 days: the passive days (Simulator.history) against x passive days and
     the last day hour by hour as a probing day reads it with no order (probe_cert.probe_day: sim.hours(h, 1, u));
  3. the case's length: the 2-, 4-, 6-, 8- and 9-day cases against the first hours of the longest case that fits in the
     EDP profiles (10 days, or fewer when the case starts late in them);
  4. standalone against the study: standalone/topo's Simulator on the same 8-day and 4-day cases.
Each: the largest |difference| over the quantities (P, Q, Y = V0^2 - V^2, V0sq, Ppcc, Qpcc).
Before the fix of 2026-12-03 (main_cases.DATA_HOURS, later_days), 3 differed: Case.demand drew the load noise (4H x n)
and then the PCC voltage's hourly noise (H) from one stream, H = hours + 24, so another length redrew the voltage noise
(Y up to 5e-5 in the A cases), and Case.mg_net drew the PV window's first day from a range that shrank with the length
(in 11 of the 24 M cases of seeds 81-83 the 9-day case started a day earlier). The 8-day data did not change (bit for
bit, all layouts, seeds 81-83 and 91-92, every hidden source). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/data_check.py

`fuse` (FLEX_MODEL.md section 6, 2026-12-06; the user: "Apply the 14.5 kW limit at the quarter-hour resolution it
represents. Check and report pre-existing exceedances separately from any caused or worsened by probing"):
  a. pre-existing: every main case of the given seeds (8 layouts, 2 draws), its first 120, 144 and 192 hours: the
     quarter-hours above the fuse with the earlier generator (`demand_before`: the fuse capped the hourly kW
     before the 4% noise), their kWh above it, and the quarter-hours whose load the fix changes (the cases whose
     passive data change); for M also the PCCs' net import above the contracted 14.5 kW; then the same two counts
     on the data the runs since the fix see (Case.demand: none by construction, checked);
  b. caused or worsened by probing, from the logged orders of ROWS (each FILE[:DAYS], DAYS the case's days as the
     run had them, 8 by default): per quarter-hour and meter, the load (M: the PCC's net import) at most the fuse
     with the order above it (caused), or above already with an upward order (worsened), and the kWh the order put
     above it. The load as the run had it: a rung whose days log `fuse_cut` ran after the fix, on Case.demand and
     the rung's own `hours`; an older rung on the earlier generator and DAYS (until 2026-12-06 every rung was read
     with the earlier generator, so the new rows' loads were not theirs). The logged orders are those accepted;
     delivery then cuts at the fuse (c), so on the new rows a count here is energy that delivery cut;
  c. the new days' logs: the energy that delivery cut at the fuse (`fuse_cut`, kWh).
    python -B experiments/node_miqp/diagnostics/data_check.py fuse SEEDS [ROWS[:DAYS] ...]   (SEEDS: 81,82,...)
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import hashlib
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, "standalone")
from ptid.runs import main_cases as mc                      # noqa: E402
from ptid.runs.node_study import BASE_KW, SEED, Simulator, join, read_rows   # noqa: E402
from topo.runs import main_cases as smc                      # noqa: E402
from topo.runs.node_study import Simulator as SSimulator     # noqa: E402

REPO = Path("..")
LAYOUTS = ("A1", "A2s2", "A2p", "N0", "M1", "M2s", "M2p", "M0")
KEYS = ("P", "Q", "Y", "V0sq", "Ppcc", "Qpcc")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()[:16]


def gap(a, b, hours=None):
    """The largest |a - b| over the quantities, on a's hours (b may be longer)."""
    return max(float(np.abs(np.asarray(a[k])-np.asarray(b[k])[:len(a[k])]).max()) for k in KEYS)


def of(f, days):
    return replace(f, hours=24*days)


def layout_job(layout):
    f = mc.make_main(layout, 81, 0, "dev")
    pairing = {}
    for d in (2, 4, 6, 8):
        sim = Simulator(of(f, d))
        day = sim.hours(0, 24*(d-1))
        for h in range(24):
            day = join(day, sim.hours(24*(d-1)+h, 1))
        pairing[d] = gap(sim.history(), day)
    longest = min(10, (mc.pool_profiles(f.pool).shape[1]-f.start)//24-1)
    ref = Simulator(of(f, longest)).history()
    nested = {d: gap(Simulator(of(f, d)).history(), ref) for d in (2, 4, 6, 8, 9) if d < longest}
    g = smc.make_main(layout, 81, 0, "dev")
    alone = {d: gap(SSimulator(of(g, d)).history(), Simulator(of(f, d)).history()) for d in (4, 8)}
    return layout, pairing, longest, nested, alone


def show(d):
    return ", ".join(f"{k} days {v:.0e}" if v else f"{k} days 0" for k, v in d.items())


def demand_before(f, extra_hours=24):
    """Case.demand before 2026-12-06 in kW (quarter-hours x meters): the fuse capped the hourly kW before the noise."""
    H = f.hours+extra_hours
    x = np.minimum(mc.pool_profiles(f.pool)[np.array(f.profiles)][:, f.start:f.start+H].T*f.scale, f.fuse_kw())
    x[:, f.singles()] *= f.single_scale
    key = [SEED, 14, f.key]
    e = np.random.default_rng(key).normal(size=(4*mc.DATA_HOURS, f.n))
    for day in mc.later_days(key, H):
        e = np.vstack([e, day.normal(size=(96, f.n))])
    return np.repeat(x, 4, axis=0)*np.clip(1+.04*e[:4*H], .5, 1.5)


def fuse_case(name_seed):
    """Part a for one case: {hours: (quarter-hours above, kWh above, quarter-hours changed, M net quarter-hours above,
    and on the data since the fix: quarter-hours above, M net quarter-hours above)}."""
    layout, seed, draw, pool = name_seed
    f = replace(mc.make_main(layout, seed, draw, pool), hours=192)
    old, new = demand_before(f, 0), f.demand(0)[0]*BASE_KW
    fuse = np.broadcast_to(np.asarray(f.fuse_kw(), float), old.shape)
    net = f.mg_net(old)-mc.FUSE_KW if f.der else None
    net_new = f.mg_net(new)-mc.FUSE_KW if f.der else None
    out = {}
    for h in (120, 144, 192):
        q = slice(0, 4*h)
        above = np.clip(old[q]-fuse[q], 0., None)
        out[h] = (int((above > 0).sum()), float(above.sum()*.25), int((np.abs(old[q]-new[q]) > 1e-9).sum()),
                  None if net is None else int((net[q] > 1e-9).sum()), int((new[q]-fuse[q] > 1e-9).sum()),
                  None if net_new is None else int((net_new[q] > 1e-9).sum()))
    return f.name, float(old.max()), out


def fuse_rows(path, days):
    """Part b (and c) for one row file: per probing day, (feeder, k, d, caused, worsened, kWh above, fuse cut kWh,
    the highest load plus order in kW)."""
    out, cache = [], {}
    for r in read_rows(path):
        pool, layout, draw, _, seed = r["feeder"].replace("main_edp_", "").split("_")
        for k, S in (r.get("splits") or {}).items():
            new = any("fuse_cut" in e for day in S.get("days") or [] for e in day.get("hourly") or [])
            key = (layout, int(seed[1:]), int(draw), pool, (S.get("hours") or 24*days) if new else 24*days, new)
            if key not in cache:                # the load as the rung's run had it (the docstring's part b)
                f = replace(mc.make_main(layout, key[1], key[2], pool), hours=key[4])
                load = f.demand()[0]*BASE_KW if new else demand_before(f)
                cache[key] = (f, f.mg_net(load) if f.der else load)
            f, load = cache[key]
            for d, day in enumerate(S.get("days") or []):
                first = f.hours-24*int(k)+24*d
                caused = worsened = 0
                kwh = cut = top = 0.
                for e in day.get("hourly") or []:
                    cut += float(e.get("fuse_cut") or 0.)
                    for i, kw in (e.get("order") or {}).items():
                        b = load[4*(first+e["hour"]):4*(first+e["hour"]+1), int(i)]
                        fuse = np.broadcast_to(np.asarray(f.fuse_kw(), float), (f.n,))[int(i)]
                        after = b+kw
                        top = max(top, float(after.max()))
                        caused += int(((b <= fuse) & (after > fuse)).sum())
                        worsened += int(((b > fuse) & (kw > 0)).sum())
                        kwh += float((np.clip(after-fuse, 0., None)-np.clip(b-fuse, 0., None)).clip(0.).sum()*.25)
                out.append((r["feeder"], k, d+1, caused, worsened, kwh, cut, top))
    return out


def fuse(seeds, row_args):
    print("a. pre-existing: quarter-hours above the fuse with the earlier generator (first 120 / 144 / 192 hours)")
    cases = [(layout, s, draw, "dev" if s < 90 else "test") for s in seeds for layout in LAYOUTS for draw in (0, 1)]
    totals = {h: [0, 0., 0, 0, 0, 0] for h in (120, 144, 192)}
    changed = {h: [] for h in totals}
    if True:                                    # one process: cheap, and the PC's cores stay with the replays
        for name, peak, out in map(fuse_case, cases):
            for h, (n_above, kwh, n_changed, n_net, n_new, n_net_new) in out.items():
                t = totals[h]
                t[0], t[1], t[2], t[3] = t[0]+n_above, t[1]+kwh, t[2]+n_changed, t[3]+(n_net or 0)
                t[4], t[5] = t[4]+n_new, t[5]+(n_net_new or 0)
                if n_changed:
                    changed[h].append(name)
            if out[192][2]:
                a, b = out[144], out[192]
                print(f"   {name}: peak {peak:.2f} kW; above {out[120][0]} / {a[0]} / {b[0]} quarter-hours "
                      f"({b[1]:.3f} kWh above in 192 h); changed {out[120][2]} / {a[2]} / {b[2]}"
                      + ("" if b[3] is None else f"; M net import above 14.5 kW: {out[120][3]} / {a[3]} / {b[3]}"))
    for h, (n_above, kwh, n_changed, n_net, n_new, n_net_new) in totals.items():
        print(f"   first {h} h, {len(cases)} cases: {n_above} quarter-hours above ({kwh:.3f} kWh), {n_changed} changed, "
              f"M net import above: {n_net}; cases whose data change: {len(changed[h])}; on the data since the fix: "
              f"{n_new} quarter-hours above, M net import above: {n_net_new}")
    if not row_args:
        return
    print("\nb. caused or worsened by probing (logged orders), c. cut at the fuse by delivery (new days)")
    for arg in row_args:
        path, _, days = arg.partition(":")
        rows = fuse_rows(path, int(days or 8))
        bad = [x for x in rows if x[3] or x[4]]
        for feeder, k, d, caused, worsened, kwh, cut, _ in bad:
            print(f"   {Path(path).name} {feeder} split {k} day {d}: caused {caused}, worsened {worsened} "
                  f"quarter-hours, {kwh:.3f} kWh above")
        print(f"   {Path(path).name}: {len(rows)} probing days; caused {sum(x[3] for x in rows)}, worsened "
              f"{sum(x[4] for x in rows)} quarter-hours, {sum(x[5] for x in rows):.3f} kWh above; cut at the fuse "
              f"{sum(x[6] for x in rows):.3f} kWh; days with any: {len(bad)}; the highest load plus order "
              f"{max((x[7] for x in rows), default=0.):.2f} kW")


if __name__ == "__main__" and sys.argv[1:2] == ["fuse"]:
    fuse([int(s) for s in sys.argv[2].split(",")], sys.argv[3:])
elif __name__ == "__main__":
    print("1. data files (sha256, first 16 hex):")
    pairs = [(REPO/"outputs/topology_study/edp_profiles.npz", Path("standalone/data/edp_profiles.npz"))]
    pairs += [(REPO/"data_external/pvgis_oviedo_2019"/n, Path("standalone/data/pvgis_oviedo_2019")/n)
              for n in ("east.csv", "south.csv", "west.csv")]
    for a, b in pairs:
        print(f"   {b.name}: study {sha(a)}, standalone {sha(b)}, {'same' if sha(a) == sha(b) else 'DIFFERENT'}")
    print("\nthe largest |difference| over P, Q, Y, V0sq, Ppcc, Qpcc:")
    with ProcessPoolExecutor(4) as pool:
        for layout, pairing, longest, nested, alone in pool.map(layout_job, LAYOUTS):
            print(f"\n{layout} (seed 81, draw 0):")
            print(f"   2. (x + 1) + 0 against x + 1 with no order: {show(pairing)}")
            print(f"   3. against the first hours of the {longest}-day case:  {show(nested)}")
            print(f"   4. standalone against the study:            {show(alone)}")
