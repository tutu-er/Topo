"""Reprice saved continuous designs and check the independent conic comparisons."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.special import ndtri
from threadpoolctl import threadpool_limits

from multi.algebra import require
from multi.records import BUDGETS, CHANNELS, cases, inputs, read, save
from .face import check
from .grid import CORE, ERRORS, MODES, local, full
from .proof import verify, fixed


def compare(x, y):
    for k, v in y.items():
        require(v == x[k], f"Cannot reproduce {k}: {v} vs {x[k]}")


def all_inputs(root):
    loc = root/"local"
    software = inputs(CORE)
    require(read(root/"status.json") == dict(software=software, sizes=[11, 12]) and
            read(loc/"environment.json")["software"] == software, "Input hashes changed")
    status = read(loc/"status.json")
    names = [c.name for c, path in cases(loc)]
    require(status["completed"] == names and not status["failures"], "Grid run incomplete")
    for name in names:
        rec = read(loc/(name+".json.gz"))
        h = rec["model"]
        active = [int(j) for j in h["devices"]]
        p = local(h["d"], h["lead"], active)
        require(rec["case"] == name, "Wrong case")
        yield name, p, rec
    for size in (11, 12):
        yield "all"+str(size), full(12, range(size)), read(root/f"all{size}.json.gz")


def control(ref, target):
    terms = [ref["nominal"], ref["repaired"]]
    err = max(abs(x/target-1) for x in terms)
    require(err < 1e-4, "Independent cone model disagrees")
    require(all(s["status"] in ("optimal", "optimal_inaccurate") and
                s["row_max"] > 0 for s in ref["steps"]), "Reference status")
    return err


def check_grid(root):
    count = Counter()
    stats = Counter()
    widths, ref_err, full_err, improvements, changes = [], [], [], [], []
    for name, p, rec in all_inputs(root):
        scale = name.startswith("all")
        compare(rec, dict(H=p.graph.H, nodes=p.graph.n, pairs=p.graph.p, offers=len(p.actions),
                          cols=p.m, multiplicity=p.mult.tolist(), price=p.price.tolist(),
                          meters=p.meters.tolist()))
        require([(r["b"], r["k"]) for r in rec["rows"]] ==
                [(b, k) for b in BUDGETS for k in CHANNELS], "Budget or slot grid changed")
        for row in rec["rows"]:
            b, k = row["b"], row["k"]
            base = row["distance"]
            cert = base["certificate"]
            compare(base, verify(p, b, k, .05, "distance", cert))
            count["distance"] += 1
            require(base["relative"] <= 1.e-5 and base["reason"] == "gap", "Distance LP")
            for t, eps in zip(row["targets"], ERRORS, strict=True):
                require(t["eps"] == eps, "Missing error level")
                for m in MODES:
                    v = t[m]
                    compare(v, verify(p, b, k, eps, m, v["certificate"]))
                    widths.append(v["relative"])
                    hist = np.asarray(v["trace"])
                    require(len(hist) == v["it"] and np.min(np.diff(hist[:, 0]), initial=0) >= 0
                            and np.max(np.diff(hist[:, 1]), initial=0) <= 0 and v["reason"] == "gap"
                            and hist[-1, :2].tolist() == v["numeric"], "Iteration history")
                    count["large" if scale else "local"] += 1
                for mode in ("joint", "plain"):
                    compare(t["old_"+mode], fixed(p, cert["n"], eps, mode)[0])
                    count["fixed"] += 1
                j, lo, hi = t["joint"], t["stars"], t["plain"]
                a, z = -ndtri(eps), -ndtri(eps/(p.graph.H-1))
                require(lo["k_low"] <= j["k_high"] and j["k_low"] <= hi["k_high"]
                        and j["k_low"] <= (2*z/(z+a))**2*lo["k_high"] and
                        j["k_low"] <= t["old_joint"]["k_high"] and
                        hi["k_low"] <= t["old_plain"]["k_high"] and
                        hi["k_low"] <= t["simple"], "Incompatible rate bounds")
                if eps != .05:
                    continue
                fb = t["face"]
                compare(fb, check(p, b, k, eps, fb["certificate"]))
                require(cert["n"] == fb["certificate"]["base"] and
                        fb["k_low"] <= t["old_joint"]["k_high"], "Wrong tie set")
                count["faces"] += 1
                if scale:
                    continue
                improvements.append(1-j["k_high"]/fb["k_low"])
                changes.append(1-j["k_high"]/hi["k_low"])
                ref_err.append(control(t["ref"], j["k_high"]))
                stats.update(s["status"] for s in t["ref"]["steps"])
                count["ref_warnings"] += bool(t["ref"]["warnings"])
                u = j["simultaneous"]
                require(u["max_error"] <= 2e-12 and min(u["trunk"]) >= 3.5-1e-12
                        and max(u["trunk"]) <= 4.5+1e-12, "Simultaneous representatives")
                count["simultaneous"] += u["compared"]
                if (b, k) == (36, 2) and "unreduced" in rec:
                    full_err.append(control(rec["unreduced"], j["k_high"]))
    require(count["local"] == 192*9 and count["large"] == 16*9 and len(full_err) == 2
            and len(ref_err) == 192 and max(widths) < .001, "Audit coverage/width")
    return dict(counts=count, max_width=max(widths), conic_solves=stats, max_discrepancy=max(ref_err),
                unreduced=full_err, strict=sum(x > 0 for x in improvements),
                over_one_percent=sum(x > .01 for x in improvements), max_gain=max(improvements),
                median_gain=np.median(improvements), median_offsets=np.median(changes))


if __name__ == "__main__":
    arg = ArgumentParser(description=__doc__)
    arg.add_argument("grid", type=Path)
    arg.add_argument("out", type=Path)
    a = arg.parse_args()
    with threadpool_limits(limits=1):
        data = check_grid(a.grid)
    print(data)
    save(a.out, data)
