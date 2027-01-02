"""Every final tree of a case, and the true tree, scored on the readings of each of its probing days. No search: the readings are rebuilt from the logged orders, as the day end does.

    PTID_ETA_HOURS=120 PTID_PENALTY=p2 python -B cross.py RUNS OUT.jsonl [WORKERS]        needs the code (ptid) and its diagnostics on the path
    PTID_ETA_HOURS=24X PTID_PENALTY=p2 python -B cross.py own RUNS OUT.jsonl WORKERS GROUP[:REGEX]...        the days of finished groups (P1 to P3) whose tree is not exact: each only against the truth, on its own readings;
                                                                                                             REGEX: only the days whose name begins with a match

Cases: every one in which NOORD's tree or one of PROP's trees (a quarter, one, four times psi) is not exact. For a day and a tree, H less the true tree's H on that day's readings:
above 0: the readings prefer the truth, so a search that ends elsewhere has missed it; below 0: the readings prefer the wrong tree, and no search by H can help."""
import json
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ARMS = {"NOORD": None, "psi/4": ("PSN", "psi5000"), "psi": ("CLN", "new"), "4 psi": ("PSN", "psi80000")}


def group(R, c, a):
    _, _, _, x, k, _, s = c.split("_")
    return R/"PIPE"/(ARMS[a][0]+("81" if s == "s81" else "8286"))/"jobs"/f"{ARMS[a][1]}_{x}_{k}_{s}"


def rows(R, c, a):
    """(the day's row, its day end)"""
    if ARMS[a]:
        D = group(R, c, a)
        return json.loads(open(D/"day.jsonl", encoding="utf-8").readline()), json.load(open(D/"end.json", encoding="utf-8"))[c]
    r, = [r for r in map(json.loads, open(R/"P1_closedR/x5_WGTnoord_s8186.jsonl", encoding="utf-8")) if r["feeder"] == c]
    return r, json.load(open(R/"P1_closedR/end_WGTnoord_s8186.json", encoding="utf-8"))[c]


def job(a):
    runs, c, arm, trees, *own = a
    from day_replay import settings_of
    from probed_baselines import case, probed_data
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import model_of, score
    r, end = own if own else rows(Path(runs), c, arm)
    settings_of(r)
    S = r["splits"]["1"]
    f = case(c, S["hours"]//24, mc.pf_of(S))
    model, _ = model_of(probed_data(f, S), load=False)
    T = {k: canonical(tuple(map(int, C)) for C in t) for k, t in trees.items()}
    T["true"] = canonical(f.truth()[0])
    H = {k: float(score(model, t)) for k, t in T.items()}
    logged = end["runs"]["N:every" if end["why"]["D"]["path"] == "N" else "L:every"]["H"]
    assert abs(H[arm]-logged) < 1e-3, (c, arm, H[arm], logged)
    return dict(case=c, day=arm, H_true=H["true"], less_true={k: round(v-H["true"], 4) for k, v in H.items() if k != "true"})


def main(runs, out, workers=3):
    assert os.environ.get("PTID_ETA_HOURS") == "120" and os.environ.get("PTID_PENALTY") == "p2"
    R, J = Path(runs), []
    E = json.load(open(R/"PAPER_v37/paper_data.json", encoding="utf-8"))
    at = {("5+1", "NOORD"): "NOORD", ("5+1 value x1/4", "PROP"): "psi/4", ("5+1", "PROP"): "psi", ("5+1 value x4", "PROP"): "4 psi"}
    wrong = {r["case"] for r in E if (r["point"], r["method"]) in at and not r["exact"]}
    for c in sorted(wrong):
        trees = {a: rows(R, c, a)[1]["trees"]["D"] for a in ARMS}
        J += [(runs, c, a, trees) for a in ARMS]
    print(len(wrong), "cases,", len(J), "days", flush=True)
    done = {(x["case"], x["day"]) for x in map(json.loads, open(out, encoding="utf-8"))} if Path(out).exists() else set()            # goes on where an earlier run stopped
    with ProcessPoolExecutor(int(workers)) as pool, open(out, "a", encoding="utf-8", newline="\n") as g:
        for x in pool.map(job, [j for j in J if j[1:3] not in done]):
            g.write(json.dumps(x)+"\n")
            g.flush()
    print("done")


def own(runs, out, workers, *groups):
    from probed_baselines import case
    from ptid.runs import main_cases as mc
    J, n = [], 0
    for g in groups:
        g, _, only = g.partition(":")
        assert (Path(runs)/"PIPE"/g/"PASSED").exists(), g
        for D in sorted((Path(runs)/"PIPE"/g/"jobs").iterdir()):
            if (D/"day.jsonl").exists() and re.match(only, D.name):
                r = json.loads(open(D/"day.jsonl", encoding="utf-8").readline())
                c, e, S = r["feeder"], json.load(open(D/"end.json", encoding="utf-8"))[r["feeder"]], r["splits"]["1"]
                assert S["hours"] == int(os.environ["PTID_ETA_HOURS"])+24 and os.environ.get("PTID_PENALTY") == "p2", D.name
                true, t = ({tuple(sorted(map(int, C))) for C in T} for T in (case(c, S["hours"]//24, mc.pf_of(S)).truth()[0], e["trees"]["D"]))
                n += 1
                if t != true:
                    J.append((runs, c, D.name, {D.name: e["trees"]["D"]}, r, e))
    print(n, "days,", len(J), "with an error", flush=True)
    with ProcessPoolExecutor(int(workers)) as pool, open(out, "w", encoding="utf-8", newline="\n") as h:
        for x in pool.map(job, J):
            h.write(json.dumps(x)+"\n")
            h.flush()
    print("done")


if __name__ == "__main__":
    own(*sys.argv[2:]) if sys.argv[1] == "own" else main(*sys.argv[1:])
