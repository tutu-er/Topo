"""The study side of the checks (DESIGN.md section 9.1), run in a subprocess on the pinned study tree that gen.source
extracts (PYTHONPATH = that tree's topology_study/), never on the working tree's ptid/. The calling process imports
nothing from ptid; the subprocess imports nothing from kernel or opt.

    study(tree, what, *args, kind="orig", eta_hours=None)
                              runs QUERIES[what](*args) in a subprocess on `tree` and returns its JSON answer
    child_env(tree, kind, eta_hours, study=True)
                              a check subprocess's environment: os.environ with every PTID_* removed, PYTHONPATH = tree,
                              UTF-8 and one thread (OMP, MKL, OpenBLAS); the study side then gets PTID_PENALTY,
                              PTID_ETA_HOURS and PTID_P_S=2 set explicitly, the opt side (study=False, check 5's opt
                              subprocess) no PTID_* at all (the only environment access in checks/: check 2 (c)'s
                              allow-list)

One subprocess per call, so per (kind, eta_hours): the study's model.py reads the price once at import (model.py:35-41
at 8190842). Every answer carries where the subprocess imported ptid from and the price its model.py read.

Queries (run in the subprocess):
    arms(names)               {arm: asdict(main_cases.arm_settings(limits("mid"))[arm])} (check 1: the SETTINGS fold;
                              check 3 compares the options' Settings with them)
    forms(specs)              [asdict(replace(arm, **changes)) for each [arm, changes]] (check 3: the study's Settings
                              of each option form, e.g. W2 with reselect_every False for OPT with reselect "conditional")
    prices(feeders)           check 4: the study's Model (node_study.model_of) on each check feeder's data under the
                              subprocess's price: eta, beta, alpha, N, ... or the ValueError it raises
    refit(feeder, arm, changes)
                              check 5 (a): node_probe2.refit with ST = the arm (with `changes`), as day_replay's start
                              runs it, then leader_fixed.certs; tree, H, solver logs, certificate, seconds
The feeders come from checks/feeders.py (plain data; this script's directory is the subprocess's sys.path[0]). The
later checks (6, 7) add their queries here.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

PRICE_KINDS = ("orig", "bic", "p2")


def child_env(tree, kind="orig", eta_hours=None, *, study=True) -> dict:
    """A check subprocess's environment: every PTID_* of this process dropped, PYTHONPATH = tree, UTF-8, and one
    thread for OpenMP, MKL and OpenBLAS (set before the child imports numpy, whatever this process has), so both sides
    of a comparison run with the same threads. study=True (9.1): the extracted study tree, with the price set
    explicitly (PTID_ETA_HOURS "0", which model.py reads as None: all the Model's hours) and p_s = 2. study=False:
    check 5's opt side (tree = standalone_opt/), with no PTID_* at all (the kernel reads none)."""
    import os
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith("PTID_")}
    env.update(PYTHONPATH=str(Path(tree)), PYTHONIOENCODING="utf-8", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1")
    if study:
        env.update(PTID_PENALTY=kind, PTID_ETA_HOURS=str(eta_hours or 0), PTID_P_S="2")
    return env


def study(tree, what, *args, kind="orig", eta_hours=None):
    """QUERIES[what](*args) in a subprocess on the extracted tree; its answer. Raises AssertionError when the
    subprocess fails, imports ptid from anywhere but `tree`, or read another price than (kind, eta_hours)."""
    if kind not in PRICE_KINDS:
        raise ValueError(f"price kind must be orig, bic or p2, not {kind!r}")
    tree = Path(tree).resolve()
    r = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--study", json.dumps([what, *args])],
                       cwd=str(tree), env=child_env(tree, kind, eta_hours), capture_output=True, text=True,
                       encoding="utf-8")
    if r.returncode:
        raise AssertionError("the study's subprocess failed: "+(r.stderr.strip().splitlines() or ["?"])[-1])
    out = json.loads(r.stdout.strip().splitlines()[-1])
    where = Path(out["ptid"]).resolve()
    if where != tree/"ptid":
        raise AssertionError(f"the study's subprocess imported ptid from {where}, not from the extracted {tree}")
    if out["price"] != [kind, eta_hours]:
        raise AssertionError(f"the study's subprocess read the price {out['price']}, not {[kind, eta_hours]}")
    return out["answer"]


# ======================================================================================================================
# the study side (in the subprocess only)
# ======================================================================================================================

def arms(names):
    from dataclasses import asdict
    from ptid.runs import main_cases as mc
    all_arms = mc.arm_settings(mc.limits("mid"))
    return {a: asdict(all_arms[a]) for a in names}


def forms(specs):
    from dataclasses import asdict, replace
    from ptid.runs import main_cases as mc
    all_arms = mc.arm_settings(mc.limits("mid"))
    return [asdict(replace(all_arms[a], **changes)) for a, changes in specs]


def prices(names):
    """Check 4: {feeder: the study's Model (node_study.model_of, the gate deciding the load) on the feeder's whole data
    under this process's price}: kind, eta_hours (model.py's module value), eta, beta, alpha, N, T, leaves, load and the
    data's digest; or raises (the exception's type) and its message."""
    import feeders                              # checks/feeders.py (this script's directory is sys.path[0])
    from ptid.method import model as mm
    from ptid.runs import node_study as ns
    out = {}
    for name in names:
        f = feeders.build(name, ns)
        data = ns.Simulator(f).history()
        rec = dict(data=feeders.data_digest(data), T=int(len(data["P"])), raises=None)
        try:
            m, load = ns.model_of(data)
            rec.update(kind=m.penalty, eta_hours=mm.ETA_HOURS, eta=m.eta, beta=m.beta, alpha=m.alpha, N=m.N,
                       leaves=m.leaves, load=bool(load))
        except ValueError as e:
            rec.update(raises=type(e).__name__, message=str(e))
        out[name] = rec
    return out


def refit(feeder, arm, changes):
    """Check 5 (a): Algorithm 1 as the study's start runs it (day_replay.start_job: main_cases.probe_settings with the
    registered budget, node_probe2.ST = the arm, here with `changes` replaced; refit(data, SECONDS) with no previous
    leader), then leader_fixed.certs (in solvelog stage "certificate", as start_job's outcome). The canonical tree, raw
    H = float(score(model, canonical(tree))), the polish moves, the gate, stop and passes of LAST_SEARCH, the Model's
    price, the outcome and the full check, the solver log and node MIQPs of each stage, log_full (solvelog.LOG reached
    solvelog.MAX, which drops later entries silently: the solver claims are then inconclusive) and the seconds."""
    import time
    from dataclasses import asdict, replace
    import feeders
    from ptid.method import model as mm, search, solvelog
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, node_probe2, node_study as ns
    diag = Path(mm.__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"
    sys.path.insert(0, str(diag))
    import leader_fixed
    mc.probe_settings(feeders.BUDGET, (), arm)
    node_probe2.ST = replace(node_probe2.ST, **changes)
    f = feeders.build(feeder, ns)
    data = ns.Simulator(f).history()
    solvelog.LOG.clear()
    solvelog.STAGE[:] = ["other", None]
    search.SOLVES.clear()
    t0 = time.perf_counter()
    tree, model, moves, kept = node_probe2.refit(data, node_probe2.SECONDS)
    t1 = time.perf_counter()
    out = node_probe2.LAST_SEARCH[0]
    n1, s1 = len(solvelog.LOG), len(search.SOLVES)
    with solvelog.stage("certificate"):
        o, summary = leader_fixed.certs(model, tree, f)
    t2 = time.perf_counter()
    X = canonical(tree)
    rounds = [x for x in out.get("rounds", []) if "trees" in x]
    passes = [dict(added=len(r["price"].get("added", [])), reselect=(r["price"].get("re_solve") or {}).get("status"),
                   removed=r["price"].get("reselect_removed", []), swaps=len((r.get("swap") or {}).get("swaps", [])),
                   polish=r.get("polish", 0)) for r in rounds]
    return dict(side="study", settings=asdict(node_probe2.ST), data=feeders.data_digest(data),
                tree=[list(C) for C in X], H=float(ns.score(model, X)), moves=moves, kept=kept,
                load=bool(out["gate"]["load"]), stop=out.get("stop"), passes=passes,
                price=dict(kind=model.penalty, eta_hours=mm.ETA_HOURS, eta=model.eta, beta=model.beta,
                           alpha=model.alpha, N=model.N, T=model.T, leaves=model.leaves),
                outcome=o, summary=summary,
                log=dict(search=[dict(x) for x in solvelog.LOG[:n1]], certificate=[dict(x) for x in solvelog.LOG[n1:]]),
                solves=dict(search=[list(x) for x in search.SOLVES[:s1]],
                            certificate=[list(x) for x in search.SOLVES[s1:]]),
                log_full=len(solvelog.LOG) >= solvelog.MAX, seconds=dict(search=t1-t0, certificate=t2-t1))


QUERIES = {"arms": arms, "forms": forms, "prices": prices, "refit": refit}


def _child(argv):
    what, *args = json.loads(argv[argv.index("--study")+1])
    from ptid.method import model
    answer = json.loads(json.dumps(QUERIES[what](*args), default=str))
    print(json.dumps(dict(answer=answer, ptid=str(Path(model.__file__).resolve().parents[1]),     # ptid/method/model.py
                          price=[model.PENALTY, model.ETA_HOURS])))
    return 0


if __name__ == "__main__":
    sys.exit(_child(sys.argv))
