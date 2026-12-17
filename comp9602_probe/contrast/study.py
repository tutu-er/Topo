"""Certify the two prices and check the fixed Topo histories and replays."""
from argparse import ArgumentParser
from importlib import metadata
import json
from math import comb
from pathlib import Path
import platform
import sys
from time import perf_counter

from threadpoolctl import threadpool_info, threadpool_limits

from prepare import HERE
from probe.model import make_case, to_json
from multi.algebra import require
from multi.records import digest, read, save
from joint.reproduce import science
from reserve.study import hashes as old_hashes, controls as earlier
from .design import integer_bound, price, separation
from .feeder import history, prepare, replay
from .proof import verify

CASES = (("small", 21, 0), ("small", 21, 6), ("n6", 67, 0), ("n6", 67, 4),
         ("n6", 66, 0), ("n6", 66, 4), ("n6", 61, 4))


def hashes():
    info = old_hashes()
    for file in ("PROTOCOL.md", "__init__.py", "design.py", "risk.py", "proof.py",
                 "feeder.py", "study.py"):
        name = "contrast/"+file
        info["source"][name] = digest(HERE/name)
    return info


def plain(x):
    return json.loads(json.dumps(x, default=to_json, allow_nan=False))


def frontier():
    def point(ans):
        if ans is None:
            return None
        p, t, c = ans
        return dict(p=float(p), t=float(t), cost=float(c))
    out = []
    for n in range(30, 73):
        out.append(dict(horizon=n, loss=point(integer_bound(12, n, 1)),
                        safe=point(integer_bound(12, n, 0)), plain=point(price(12, n, 1)),
                        hits_at_384=float(separation(12, n, 384))))
    return out


def highlights(v):
    lp = v["small"]
    return dict(tests=len(lp), feasible=sum(r["status"] == 0 for r in lp),
                max_cost_gap=max(r.get("gap", 0.) for r in lp),
                max_residual=max(r.get("violation", 0.) for r in lp),
                comparisons=[{k: r[k] for k in ("d", "actions", "pairs", "iterations", "cost")}
                             for r in lp if not r["cut"] and r["metric"] == "hit" and r["demand"] == 2],
                scales=v["scales"], hits_at_384=str(separation(12, 48, 384)),
                curves=frontier(), aliases=[(a["horizon"], a["distinct"]) for a in v["bad"]],
                budget_384={k: val for k, val in v["budget_384"].items() if k != "rows"},
                once=[{k: a[k] for k in ("d", "active", "cost", "risk", "pairs_by_coverage")}
                      for a in v["once"]],
                twice=[{k: a[k] for k in ("active", "cost", "n", "p", "t", "risk") if k in a}
                       for a in v["lifts"]])


def case_study(case, stored=None):
    t0 = perf_counter()
    h, u, meta = prepare(case.inputs)
    w = history(h, case.name == "n6-67-4", stored)
    s = w["summary"]
    d = meta["d"]
    if d == 12:
        require(s["two_hit_core"] == 1+comb(d, 2)+d == 79 and s["core"] == 299,
                "Insufficient coverage of population constraints")
    brief = dict(history=s, status=meta["status"], active=sorted(meta["active"]),
                 readers=meta["readers"], proposal=meta["proposal"], menu=meta["menu_size"],
                 min_margin=meta["min_margin"], controls=len(meta["screen"]["controls"]))
    output = dict(offers=meta, fit=w)
    if meta["status"] == "ready":
        val = replay(case, h, u, meta, s["cap"])
        output["validation"] = val
        scores = {k: {f: row[f] for f in ("correct", "total", "wrong", "undecided")}
                  for k, row in val["rates"].items()}
        brief.update(cost=meta["plan"]["cost"], actual=val["actual"],
                     truth_inside=val["truth"]["truth_in_set"], erase=meta["erase"],
                     rates=scores, risk=meta["risk"]["upper"], once=meta["no_loss"]["risk"]["upper"])
    else:
        brief["blind"] = meta["blind"]
    output["seconds"] = perf_counter()-t0
    return output, brief


def run(folder, base, check=False, compare=None):
    start = perf_counter()
    source = hashes()
    if not check:
        folder.mkdir(exist_ok=False, parents=True)
        versions = {q.split("==")[0]: metadata.version(q.split("==")[0])
                    for q in (HERE/"requirements.txt").read_text().splitlines() if q}
        save(folder/"environment.json", dict(**source, python=sys.version, versions=versions,
             os=platform.platform(), threads=[(x["internal_api"], x["num_threads"])
                                             for x in threadpool_info()]))
    else:
        env = read(folder/"environment.json")
        require(all(env[k] == v for k, v in source.items()), "Source hash mismatch")
    files = []

    def record(name, data):
        files.append(name)
        path = folder/name
        if check:
            require(science(plain(data)) == science(read(path)), "Recheck failed for "+name)
        else:
            save(path, data)
        if compare:
            require(science(read(path)) == science(read(compare/name)), "Run mismatch for "+name)

    t0 = perf_counter()
    proofs = verify()
    proofs["seconds"] = perf_counter()-t0
    record("proofs.json.gz", proofs)
    results = {}
    for args in CASES:
        c = make_case(*args)
        name = c.name+".json.gz"
        prior = read(folder/name)["fit"]["parameters"] if check else None
        data, brief = case_study(c, prior)
        results[c.name] = brief
        record(name, data)
        print(c.name, brief["status"], "floor points", brief["history"]["total"],
              "min slack", round(brief["history"]["margin"], 5),
              "AC successes", [x["correct"] for x in brief.get("rates", {}).values()], flush=True)
    summary = dict(design=highlights(proofs), cases=results, controls=earlier(base))
    require(hashes() == source, "Source changed during run")
    record("summary.json", summary)
    if not check:
        save(folder/"timing.json", dict(seconds=perf_counter()-start))
    if compare:
        print("Non-timing calculations match on", len(files), "files.")
    print("Verified." if check else "Saved.", summary["design"]["tests"],
          "direct LPs.", round(perf_counter()-start, 2), "seconds.")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--baseline", required=True, type=Path)
    p.add_argument("--compare", type=Path)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    with threadpool_limits(1):
        run(args.folder, args.baseline, args.check, args.compare)
