"""The stored probing days against the production package, without solving anything again:

    python -B stored.py GROUP_DIR [GROUP_DIR ...] [--workers 4] [--match new_A1] [--search]
    (from topology_study; GROUP_DIR/jobs/*/day.jsonl, end.json)

For each stored day, the package draws the case, offers its menus hour by hour, delivers the stored orders and reads the meters.
Then it scores both of DUAL's stored trees on those readings. Compared with what the server stored: every order is one of the
offers; the committed and the settled money and the energy; the power cap; eta and the line price; both scores at full
precision; DUAL's choice; the accuracy. So the resource model, the readings, the model and its score, DUAL's
rule and the evaluation are checked on production rows; the searches and the orders themselves are what trace.py compares.
--search also runs DUAL's two searches again from the stored leader, with the production limits (5 to 40 minutes a day): every node
MIQP of the stored days was proved, so the trees should be the stored ones on any computer."""
import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(key, "1")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def order_of(stored, offers, n, kw):
    """The stored order (kW, rounded to 1e-6) as the offers it was taken from, in pu."""
    import numpy as np
    u, worst = np.zeros(n), 0.
    for i, x in stored.items():
        a = min((a for a, _ in offers[int(i)]), key=lambda a: abs(a*kw-x))
        u[int(i)], worst = a, max(worst, abs(a*kw-x))
    return u, worst


def check(job, search=False):
    """(name, the largest differences, the faults) of one stored day."""
    from ptid.prop.evaluation.accuracy import accuracy
    from ptid.prop.identification.model import model_of, score
    from ptid.prop.identification.sets import canonical, junction_lines
    from ptid.prop.probing.day_end import choose, dual
    from ptid.prop.probing.orders import cap_kw
    from ptid.prop.resources.cases import case_of
    from ptid.prop.resources.participants import participants
    from ptid.prop.resources.simulator import Simulator, join
    from ptid.prop.resources.units import BASE_KW
    job, bad, far = Path(job), [], {}
    row = json.loads((job/"day.jsonl").read_text(encoding="utf-8").splitlines()[0])
    (split,), (end,) = row["splits"].values(), json.loads((job/"end.json").read_text(encoding="utf-8")).values()
    day, case = split["days"][-1], case_of(row["feeder"], split["hours"])
    first, sim = split["hours"]-24, Simulator(case)
    data, people = sim.hours(0, first), participants(case, sim, first)

    def near(what, a, b, tol):
        far[what] = max(far.get(what, 0.), abs(a-b))
        if not abs(a-b) <= tol*max(1., abs(b)):
            bad.append(f"{what}: {a!r}, stored {b!r}")
    settled = kwh = 0.
    for h, e in enumerate(day["hourly"]):
        u, worst = order_of(e["order"], people.menu(h), case.n, BASE_KW)
        near("an order's distance from an offer, kW", worst, 0., 1e-6)
        if sum(map(abs, e["order"].values())) > cap_kw(case.n)+1e-4:
            bad.append(f"hour {h}: over the cap")
        near("an hour's committed CNY", people.committed(u), e["cost"], 1e-6)
        dp, dq, got = people.deliver(h, u)
        settled, kwh = settled+got["settled"], kwh+got["kwh_delivered"]
        data = join(data, sim.hours(first+h, 1, dp, dq))
    near("the day's settled CNY", settled, day["settled"], 1e-6)
    near("the day's delivered kWh", kwh, day["kwh_delivered"], 2e-4)            # stored to 0.001 an hour
    model, _ = model_of(data, eta_hours=first)
    near("eta", model.eta, end["penalty"]["eta"], 1e-12)
    near("beta", model.beta, end["penalty"]["beta"], 1e-12)
    H = {}
    for side in "NL":
        run = end["runs"][f"{side}:every"]
        H[side] = score(model, canonical(end["trees"][f"{side}:every"]))
        near("H", H[side], run["H"], 1e-11)
    path = dict(new="N", leader="L")[choose(H["N"], H["L"])]
    if path != end["why"]["D"]["path"]:
        bad.append(f"DUAL takes {path}, stored {end['why']['D']['path']}")
    tree = canonical(end["trees"]["D"])
    if tree != canonical(end["trees"][f"{path}:every"]):
        bad.append("DUAL's tree")
    if search:
        _, found, again = dual(data, canonical(end["trees"]["L0"]), first)
        for side, name in dict(N="new", L="leader").items():
            if canonical(again["runs"][name]["tree"]) != canonical(end["trees"][f"{side}:every"]):
                bad.append(f"the search from {name}: another tree, H {again['runs'][name]['H']}, stored {H[side]}")
        if found != tree:
            bad.append("DUAL run again gives another tree")
    got = accuracy(tree, case)
    names = dict(n="n", kept="kept", right="right", rb="behind_right", nb="behind", cabs="cabinets_found", ncab="cabinets",
                 true="found", false="false")
    was = end["meas"]["D"]
    if any(got[mine] != was[theirs] for theirs, mine in names.items()) or got["exact"] != bool(was["exact"]):
        bad.append(f"accuracy: {got}, stored {was}")
    return job.name, far, bad, dict(n=case.n, kept=got["kept"], junctions=len(junction_lines(tree)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("groups", nargs="+", type=Path)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--match", default="")
    ap.add_argument("--search", action="store_true")
    a = ap.parse_args()
    bad = 0
    for g in a.groups:
        jobs = [p for p in sorted((g/"jobs").iterdir()) if a.match in p.name and (p/"end.json").exists()]
        with ProcessPoolExecutor(a.workers) as pool:
            out = list(pool.map(check, jobs, [a.search]*len(jobs)))
        worst = {}
        for name, far, faults, _ in out:
            worst = {k: max(worst.get(k, 0.), v) for k, v in far.items()}
            bad += len(faults)
            for f in faults:
                print(f"  {g.name}/{name}: {f}")
        kept, n = (sum(x[3][k] for x in out) for k in ("kept", "n"))
        print(f"{g.name}: {len(out)} days, {sum(not x[2] for x in out)} reproduced; MAST accuracy {100*kept/max(n, 1):.2f}% "
              f"({kept} of {n}). Largest differences: "+", ".join(f"{k} {v:.1e}" for k, v in worst.items()), flush=True)
    return bool(bad)


if __name__ == "__main__":
    raise SystemExit(main())
