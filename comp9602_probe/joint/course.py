"""Small, self-contained run for the five-page COMP9602 paper.

python -B -m joint.course ../course-run
python -B -m joint.course ../course-run --check
No full-catalogue or broad benchmark run is needed.
"""
from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from threadpoolctl import threadpool_limits

from prepare import HERE
from probe.model import make_case
from verify import rebuild, lines, compare
from multi.algebra import require
from multi.feeders import network
from multi.records import inputs, read, save
from .balance import Decisions, units
from .benchmark import CODE, METHODS, run_one
from .design import optimize
from .example import example
from .grid import record
from .panel import local, independent_check
from .proof import fixed, verify
from .reference import lifted
from .reproduce import science

FILES = CODE+["../joint/"+f for f in ("converse.py", "example.py", "course.py", "reproduce.py")]
CASES = (("small", 21, 0), ("n6", 61, 0))
SETTINGS = ((36, 2), (80, 1))  # tenths CNY and paired slots per trial


def point(p, b, k):
    old = optimize(p, b, k, mode="distance", tol=2.e-7)
    length = record(p, b, k, .05, old)
    control = record(p, b, k, .05, optimize(p, b, k, .05, "plain", 5.e-5, initial=old))
    results = {}
    for method in METHODS:
        v, _ = run_one(method, p, b, k, .05)
        results[method] = dict(**record(p, b, k, .05, v), calls=v["calls"],
                               init=v["init_lp"], moves=v["moves"])
    return dict(b=b, k=k, distance=length, plain=control, methods=results, ref=lifted(p, b, k))


def certify(p, x, label):
    b, k = x["b"], x["k"]
    values = x["methods"]
    for mode, v in [("distance", x["distance"]), ("plain", x["plain"]),
                    *(("joint", values[m]) for m in METHODS)]:
        cert = verify(p, b, k, .05, mode, v["certificate"])
        require(v["reason"] == "gap" and all(v[a] == y for a, y in cert.items()),
                "Failed bound reconstruction")
        if mode == "joint":
            h = np.asarray(v["trace"])
            require(v["it"] == len(h) and h[-1, :2].tolist() == v["numeric"] and
                    np.all(np.diff(h[:, 0]) >= 0) and np.all(np.diff(h[:, 1]) <= 0),
                    "Iteration record")
    z = values["newton"]
    low, high = z["k_low"], z["k_high"]
    require(max(v["k_low"] for v in values.values()) <= min(v["k_high"] for v in values.values())
            and z["relative"] <= 2.1e-6, "Missing common optimum")
    ref = x["ref"]
    require(abs(ref["nominal"]/high-1) < 1.e-4 and abs(ref["repaired"]/high-1) < 1.e-4
            and all(a["status"] in ("optimal", "optimal_inaccurate") for a in ref["steps"]),
            "Explicit reference comparison")
    w = np.asarray(z["certificate"]["n"])/2**40
    f = p.project(w)[0]
    dec = Decisions(p.graph).optimize(f)
    require(low-1.e-6 <= units(.05)/dec.rate <= high+1.e-6, "Fixed-decision control")
    old = x["distance"]
    adjusted = fixed(p, old["certificate"]["n"])[0]
    require(high < min(adjusted["k_high"], x["plain"]["k_high"])+1.e-3, "Nested designs")
    return dict(label=label, b=b/10, k=k, H=p.graph.H, menu=len(p.actions), cols=p.m,
                edges=p.graph.p, nodes=p.graph.n, initial=old["lower"], final=min(f),
                allocation=w, cash=float(p.price@w/10), slots=float(p.meters@w),
                idle=float(w[0]), neutral=x["plain"]["k_high"], adjusted=adjusted["k_high"],
                lower=low, upper=high, width=z["relative"], init=z["init"],
                steps={m: values[m]["it"] for m in METHODS},
                qp=Counter(str(v["qp"]) for v in z["moves"]), mass=z["masses"],
                margins=z["margin"], ref=ref["nominal"], repaired=ref["repaired"],
                reference_status=Counter(t["status"] for t in ref["steps"]))


def binary(folder):
    log = []
    for row in lines(folder/"designs.jsonl.gz"):
        def select(kind):
            q = row[kind]
            c = q["closest"]
            return dict(lo=q["continuous_lo"], hi=q["continuous_hi"], cost=q["cost"],
                        counts=q["counts"], nlo=q["integer_lo"], nhi=q["integer_hi"],
                        right=c["right"], wrong=c["wrong"], open=c["abstain"])
        log.append(dict(name=row["id"], gap=row["gap"], reference=row["reference"]["value"],
                        robust=select("robust"), point=select("point")))
    require(len(log) == 6, "Binary coverage")
    return log


def ac_pair(path):
    subprocess.run([sys.executable, "-B", "-m", "probe.run", "--suite", "pair", "--out", str(path)],
                   cwd=HERE, check=True)
    save(path/"verification.json", rebuild(path))


def compare_course(a, b):
    require(science(read(a/"calculations.json.gz")) == science(read(b/"calculations.json.gz"))
            and read(a/"summary.json") == read(b/"summary.json"), "Changed paper outputs")
    print("Reproduced four course designs and the integer proof.", compare(a/"pair", b/"pair"))


def run(path, check=False):
    hashes = inputs(FILES)
    if not check:
        path.mkdir(exist_ok=False, parents=True)
        ac_pair(path/"pair")
    else:
        require(rebuild(path/"pair")["tally"] == read(path/"pair/verification.json")["tally"],
                "Paired AC reconstruction")
    dest = path/"calculations.json.gz"
    old = read(dest)["data"] if check else []
    data, summary = [], []
    for i, key in enumerate(CASES):
        c = make_case(*key)
        net = network(c.inputs)
        h = net.evidence
        args = h["d"], h["lead"], list(net.flex)
        p = local(*args)
        independent_check(p, *args)
        require(all(v["status"] == "covered" for v in h["trees"].values()), "History endpoints")
        rows = []
        for j, (b, k) in enumerate(SETTINGS):
            x = old[i]["runs"][j] if check else point(p, b, k)
            require((x["b"], x["k"]) == (b, k), "Unexpected setting")
            r = certify(p, x, c.name)
            rows.append(x)
            summary.append(r)
            print(c.name, b/10, k, round(r["lower"], 7), round(r["upper"], 7), r["steps"])
        data.append(dict(name=c.name, history=h, runs=rows))
    require(hashes == inputs(FILES), "Source drift")
    ans = dict(rows=summary, example=example(), binary=binary(path/"pair"))
    detail = dict(files=hashes, data=data)
    if check:
        from probe.model import to_json
        for obj, source in [(ans, path/"summary.json"), (detail, dest)]:
            require(json.loads(json.dumps(obj, default=to_json)) == read(source), "Changed course data")
        print("Inputs, endpoints, feasible decisions, prices and binary replay verified.")
    else:
        save(dest, detail)
        save(path/"summary.json", ans)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--compare", type=Path)
    a = ap.parse_args()
    with threadpool_limits(limits=1):
        run(a.directory.resolve(), a.check)
        if a.compare:
            compare_course(a.directory, a.compare)
