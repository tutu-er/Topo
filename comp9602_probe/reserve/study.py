"""Build or independently check the small course study."""
from argparse import ArgumentParser
from importlib import metadata
import json
from pathlib import Path
import platform
import sys
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits, threadpool_info

from prepare import HERE, check_vendor
from probe.model import make_case, to_json
from multi.algebra import require
from multi.records import save, read, digest
from joint.reproduce import science
from joint.course import binary
from joint.policy import results as old_policy
from .feeder import setup, witnesses, validation
from .model import Problem, bisect, planes, TARGET
from .proof import certify, integer
from .reference import blind, signed
from .sampling import sampling_check


CASES = (("small", 21, 0), ("small", 21, 6), ("n6", 61, 0), ("n6", 61, 4))
MIXED = (1.,)*3+(1.5,)*4+(2.,)*3
SAME = (1.,)*10
ROWS = {
    "six": Problem((1.,), 4000, 2000, 4),
    "base": Problem(SAME, 0, 0, 4),
    "static": Problem(SAME, 4000, 0, 4),
    "cheap": Problem(SAME, 4000, 2000, 2),
    "main": Problem(SAME, 4000, 2000, 4),
    "high": Problem(SAME, 4000, 2000, 8),
    "less": Problem(SAME, 3000, 2000, 4),
    "more": Problem(SAME, 5000, 2000, 4),
    "mixed": Problem(MIXED, 4000, 2000, 4),
    "mixup": Problem(MIXED, 5000, 2000, 4),
    "mixstatic": Problem(MIXED, 4000, 0, 4),
    "mixlow": Problem(MIXED, 4000, 2000, 2),
}


def plain(x):
    return json.loads(json.dumps(x, allow_nan=False, default=to_json))


def hashes():
    lock = check_vendor()
    names = ["config.json", "source_lock.json", "requirements.txt", "prepare.py", "box_check.py",
             "verify.py", "reserve/PROTOCOL.md"]
    for folder in ("probe", "multi", "joint", "reserve"):
        names.extend(p.relative_to(HERE).as_posix() for p in sorted((HERE/folder).glob("*.py"))
                     if p.name not in ("paper.py", "check_pdf.py"))
    return dict(topo=lock["commit"], source={name: digest(HERE/name) for name in names})


def solve(p):
    result = dict(planes=planes(p))
    if len(set(p.noise)) == 1:
        result["single"] = bisect(p)
    return result


def evaluate(p, results):
    single = len(set(p.noise)) == 1
    require(set(results) == ({"planes", "single"} if single else {"planes"}), "Missing algorithm")
    checks = {k: certify(p, z) for k, z in results.items()}
    for key, z in results.items():
        trace = z["trace"]
        require(checks[key]["gap"] <= 1.e-6 and checks[key]["success"] >= TARGET, "Cost certificate")
        if trace:
            tr = np.array(trace)
            require(tr.shape[1] == 4 and np.all(np.diff(tr[:, 1]) <= 1.e-7)
                    and np.all(np.diff(tr[:, 0]) >= -1.e-4)
                    and tr[-1, 1] <= (1+2.1e-8)*tr[-1, 0], "Trace mismatch")
    require(max(x["lower"] for x in checks.values()) <= min(x["upper"] for x in checks.values()),
            "Disjoint bounds on the same problem")
    key = "single" if single else "planes"
    result, chk = results[key], checks[key]
    whole = integer(p, result, chk)
    require(not single or whole["optimal"], "Unresolved matched integer cost")
    require(whole["success"] >= TARGET and whole["cost"] <= chk["upper"]+p.n+p.price,
            "Rounding guarantee")
    return dict(noise=p.noise, loss=p.loss, price=p.price, cap=p.cap,
                method=result["method"], bounds=checks, whole=whole, plan=result["plan"],
                rounds={k: len(z["trace"]) for k, z in results.items()},
                reruns=results["planes"]["retries"], lower=chk["lower"], upper=chk["upper"],
                rho=chk["price"], relative=chk["gap"])


def controls(base):
    old = read(base/"summary.json")
    rows = binary(base/"pair")
    require(rows == old["binary"] and len(rows) == 6, "Inconsistent binary control")
    toy = read(base/"pair"/"toy.json")
    require(all(z["lo"] <= z["exact"] <= z["hi"] and z["hi"]-z["lo"] < 1.e-6
                for z in toy), "Scalar controls")
    policy = read(base/"policy.json")
    require(plain(old_policy()) == policy and policy["slot_switch"] < 29/17 < policy["time_switch"],
            "Six-home decision control")
    bc = [v for v in rows if "-BC-" in v["name"]]
    return dict(binary=bc, total={m: {field: sum(w[m][field] for w in bc)
                                     for field in ("right", "wrong", "open")} for m in ("robust", "point")},
                toy=[{k: x[k] for k in ("case", "lo", "hi", "exact")} for x in toy],
                six=policy["points"], columns=policy["columns"])


def extra_checks(rows):
    a, b = rows["less"], rows["main"]
    require(abs(a["plan"][-1]+1000-b["plan"][-1]) < .01
            and abs(b["plan"][0]-a["plan"][0]) < .01, "Residual invariance")
    require(rows["high"]["whole"]["cost"] == rows["static"]["whole"]["cost"], "Price boundary")
    require(rows["cheap"]["whole"]["plan"][-1] == 2000, "Upper end")
    require(rows["mixed"]["upper"]+4000 >= rows["mixup"]["lower"]
            and rows["mixed"]["lower"]+4000 <= rows["mixup"]["upper"], "Unequal-meter translation")
    # Outside the covered range always restore the 2600-record site first.
    c = ROWS["main"].c[0]
    from scipy.special import ndtr
    chance = lambda x: float(np.prod(ndtr(np.sqrt(c*np.array(x)))))
    bad = dict(x=[2600, 5000], loss=4000, cap=3000, attainable=chance([2600, 4000]),
               fictitious=chance([1600, 5000]))
    require(bad["attainable"] > .95 > bad["fictitious"], "Missing short-list counterexample")
    sampling = sampling_check(ROWS["main"])
    peak = int(np.ceil(sum(b["whole"]["plan"][:-1])/sampling["trials"]))
    require(peak <= sampling["slots"] < sampling["limits"]["fixed"]["min_slots"],
            "Feedback must change feasibility at the stated rate")
    sampling["peak"] = peak
    return dict(sampling=sampling, extension=signed(ROWS["main"], b["whole"]["plan"]),
                six_extension=signed(ROWS["six"], rows["six"]["whole"]["plan"]),
                outside=bad, max_gap=max(v["gap"] for x in rows.values() for v in x["bounds"].values()))


def run(folder, base, check=False, compare=None):
    start = perf_counter()
    source = hashes()
    if not check:
        folder.mkdir(exist_ok=False, parents=True)
        versions = {q.split("==")[0]: metadata.version(q.split("==")[0])
                    for q in (HERE/"requirements.txt").read_text().splitlines() if q}
        save(folder/"environment.json", dict(**source, python=sys.version, versions=versions,
             os=platform.platform(), threads=[(t["internal_api"], t["num_threads"]) for t in threadpool_info()]))
    else:
        env = read(folder/"environment.json")
        require(all(env[k] == v for k, v in source.items()), "Inputs or code changed")
    record = folder/"solutions.json.gz"
    methods = read(record) if check else {k: solve(p) for k, p in ROWS.items()}
    rows = {k: evaluate(p, methods[k]) for k, p in ROWS.items()}
    if not check:
        save(record, methods)
    aux = extra_checks(rows)
    print("Designs", len(rows), "worst verified relative gap", aux["max_gap"], flush=True)
    results = {}
    for args in CASES:
        case = make_case(*args)
        h, menu, info = setup(case.inputs)
        path = folder/(case.name+".json.gz")
        old = read(path) if check else {}
        data, history = {}, {}
        for label, inside in (("outside", False), ("inside", True)):
            if inside and case.name not in ("small-21-0", "n6-61-4"):
                continue
            saved = old[label]["parameters"] if check else None
            w = witnesses(h, info, menu[1], saved, inside)
            data[label], history[label] = w, w["summary"]
        row = rows["six" if args[0] == "small" else "main"]
        replay = validation(case, h, menu, info, row, history["outside"]["cap"])
        data.update(network=info, replay=replay, alias=blind(h, menu, info))
        if not check:
            save(path, data)
        else:
            require(science(plain(data)) == science(old), f"Reconstruction failed for {case.name}")
        results[case.name] = dict(**history, anchor_independent_ceiling=data["alias"]["upper"],
                                  actual=replay["actual"], proposal=info["proposal"],
                                  correct=replay["correct"], errors=replay["wrong"],
                                  repeats=replay["total"], truth_inside=replay["truth"]["truth_in_set"])
        print(case.name, "minimum score margin", round(history["outside"]["min_slack"], 3),
              "AC correct", replay["correct"], "/", replay["total"], flush=True)
    summary = plain(dict(rows=rows, aux=aux, feeders=results, earlier=controls(base)))
    require(source == hashes(), "Inputs changed during the run")
    if not check:
        save(folder/"summary.json", summary)
        save(folder/"timing.json", dict(seconds=perf_counter()-start))
    else:
        require(summary == read(folder/"summary.json"), "Summary mismatch")
    if compare:
        names = ["solutions.json.gz", "summary.json"]+[k+".json.gz" for k in results]
        require(all(science(read(compare/s)) == science(read(folder/s)) for s in names),
                "Cross-run comparison failed")
        print("All numerical records matched, excluding timing.")
    print("Checks complete." if check else "Saved results.", round(perf_counter()-start, 2), "seconds")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--baseline", type=Path, required=True)
    cli.add_argument("--check", action="store_true")
    cli.add_argument("--compare", type=Path)
    a = cli.parse_args()
    with threadpool_limits(1):
        run(a.output, a.baseline, a.check, a.compare)
