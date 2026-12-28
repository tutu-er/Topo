"""One job of the remaining development experiments (experiments/node_miqp/remaining/PLAN_REMAINING.md): one case, one
process, one folder. PROP is unchanged: every job runs the pinned code, and the tools of that checkout do the work.

  x0 DIR CASE --days D --arm PROP|SB|PROP-votes|PROP-swaps|PROP-greedy [--noise Z] [--start-hour H] [--budget] [--hidden PLACE:SHARE:KIND]
        [--span16]                 Algorithm 1 (or SB) on D passive days
  start DIR CASE [--span16]        PROP's 5 + 0 start for a probing day (day_replay.py starts, arm WGT)
  day DIR CASE --kind proposed|noord|psi5000|psi80000 --start ROWS [--span16]
                                   the probing day from that start, its day end (both starts), and every check of P1.3's jobs
  transfer DIR CASE --rows DAYS [--sb]   every builder, RNJ and RG with the paper's tolerances and (--sb) SB on the data of a
                                   logged probing day
  final GROUPDIR PLAN.json         the finished group: digests, settings, matched data; writes SHA256SUMS

Every step's output is kept, and a repeated job continues after its last finished step. done.json is written last, with the
digests of the outputs. A job that finds something wrong with its data or settings exits 3 (never repeated); any other
failure may be repeated by the queue.

Arms: PROP = main_cases arm WGT. PROP-votes: the first tree chooses among the lines of every builder (at least 1 vote, not 3).
PROP-swaps: no pass of swaps. PROP-greedy (2026-12-25, a labelled baseline): the greedy union search in place of the node MIQP at
nodes of more than 9 children, in line generation and swaps; the certificate keeps the node MIQP. Each differs from WGT in that one
setting. --budget: robustness.py's run budget (3600 s for a node
MIQP until the run is 2 h old, 240 s until 3 h, then 60 s); every row counts the solves it shortened."""

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import time
import traceback
from dataclasses import replace
from pathlib import Path

HERE = Path(__file__).resolve().parent
PIN = os.environ.get("PIPE_COMMIT", "fbe496d0fef33a2b5684904307fad48b3c538ddb")
WRAPPER = os.environ.get("PIPE_WRAPPER", str(HERE/"edp_span16.py"))      # what installs the real feeders' cases for a tool
D3 = "START_CLIMB=0,SWITCH_CLIMB=0"
ARMS = {"PROP": "WGT", "SB": "SB", "PROP-votes": "WGT1", "PROP-swaps": "WGTW", "PROP-greedy": "WGTG"}
SEEDS = range(81, 87)                       # development seeds only
VALUE = {"psi5000": 5000., "psi80000": 80000.}      # psi x m in CNY; the reference is 20000


class Wrong(Exception):
    """Something is wrong with the data or the settings: repeating the job cannot help."""


def need(ok, why):
    if not ok:
        raise Wrong(why)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rows(path):
    return [json.loads(x) for x in Path(path).read_text(encoding="utf-8").splitlines() if x.strip()]


def save(path, value):
    """Written whole or not at all."""
    from ptid.runs.node_study import _plain
    t = Path(str(path)+".part")
    t.write_text(json.dumps(value, default=_plain)+"\n", encoding="utf-8")
    os.replace(t, path)


def name_of(r):
    return r["feeder"]["name"] if isinstance(r["feeder"], dict) else r["feeder"]


def parts(name):
    pool, layout, draw, n, seed = name.replace("main_edp_", "").split("_")
    return pool, layout, int(draw), int(seed[1:])


def tools():
    import ptid
    return Path(ptid.__file__).resolve().parents[1]/"experiments/node_miqp/diagnostics"


# ------------------------------------------------------------------ the case
def install(span16):
    """The pinned code with the three one-setting arms added, and (span16) the real feeders of real_feeders.py."""
    from ptid.runs import main_cases as mc
    if not getattr(mc, "_pipe", None):
        old = mc.arm_settings

        def arm_settings(st):
            arms = old(st)
            W = arms["WGT"]
            need(W.first_votes == 3 and W.node_swap and W.wide_node_miqp and not W.wide_node_greedy and not W.node_pairs and
                 not W.pair_swap, "WGT's settings are not the expected ones")
            arms["WGT1"], arms["WGTW"] = replace(W, first_votes=1), replace(W, node_swap=False)
            arms["WGTG"] = replace(W, wide_node_greedy=True)
            return arms
        mc.arm_settings, mc._pipe = arm_settings, True
    if span16:
        import edp_span16
        edp_span16.install()


def case(name, days, noise=1., start_hour=None, hidden=None):
    from ptid.runs import main_cases as mc
    pool, layout, draw, seed = parts(name)
    need(seed in SEEDS and (pool == "dev" or layout.startswith("F")), f"refused: {name}")
    f = mc.make_main(layout, seed, draw, pool)
    need(f.name == name, f"{name} is built as {f.name}")
    f = replace(f, hours=24*days, v_noise=f.v_noise*noise)
    if start_hour is not None:
        f = replace(f, start=start_hour)
    need(f.start+f.hours+24 < mc.pool_profiles(f.pool).shape[1], f"{days} days from hour {f.start} do not fit")
    if hidden:
        place, share, kind = hidden.split(":")
        f = replace(f, hidden=(place, float(share), kind))
    return f


def digest(*arrays):
    h = hashlib.md5()
    for a in arrays:
        h.update(a.tobytes())
    return h.hexdigest()


def tolerances(days):
    t = json.loads((HERE/"builder_tol_P1.json").read_text())
    need(t["kind"] == "builder_tol" and not t["partial"], "not the registered tolerances")
    return {b: float(t["chosen"][b][str(days)]) for b in ("rnj", "rg")}


# ------------------------------------------------------------------ x + 0
def x0(a, D):
    if (D/"row.json").exists():
        return ["row.json"]
    import numpy as np
    from ptid.method import search
    from ptid.method.sets import canonical, laminar
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator, model_of, score
    need(not os.environ.get("PTID_ETA_HOURS"), "x + 0 needs PTID_ETA_HOURS unset")
    install(a.span16)
    f = case(a.case, a.days, a.noise, a.start_hour, a.hidden)
    data = Simulator(f).history()
    if a.noise != 1.:                              # the same draws, scaled, and nothing else changed
        z, o = (replace(f, v_noise=f.v_noise/a.noise*k) for k in (1e-9, 1.))
        z, o = Simulator(z).history(), Simulator(o).history()
        need(digest(data["P"], data["Q"]) == digest(o["P"], o["Q"]), "the powers differ from the normal condition")
        q = np.sqrt(z["V0sq"])
        need(np.allclose(np.sqrt(data["V0sq"])-q, a.noise*(np.sqrt(o["V0sq"])-q), rtol=1e-5, atol=1e-11),
             "the noise is not the normal draws scaled")
    if a.days > 8:                                 # the first 8 days are the 8-day case's
        s = Simulator(replace(f, hours=192)).history()
        # The power flow repeats its passes until the worst hour of the whole record has settled (1e-11), so a longer record
        # may get one pass more: its V^2 may differ by rounding (1.7e-13 in 2 of the 32 noise cases), nothing else may.
        need(all(np.array_equal(data[k][:192], s[k]) for k in ("P", "Q", "V0sq")) and np.allclose(data["Y"][:192], s["Y"], rtol=0, atol=1e-11),
             "the days are not nested")
    false, seen, old, cut = [], {}, search._params, None
    if a.budget:
        import robustness as R
        search._params = B = R.Budget(old, R.STEPS)
    if a.hidden:                                   # the final lines over the model's leaves, to certify false ones below
        report = mc.source_report

        def keep(m, lines, *r):
            seen["m"], seen["lines"] = m, [tuple(C) for C in lines]
            return report(m, lines, *r)
        mc.source_report = keep
    try:
        row = mc.one(f, "mid", 60., (ARMS[a.arm],))
        if a.budget:
            cut = dict(B.cut)
    finally:
        search._params = old
    arm = row["arms"][ARMS[a.arm]]
    tree, truth = canonical(tuple(C) for C in arm["tree"]), canonical(f.truth()[0])
    need(laminar(tree), "the tree's lines cross")
    if a.arm == "PROP-greedy":
        exact = [s for s in arm["solve_log"] if s["kind"] == "node" and s["step"] != "certificate"]
        need(not exact, f"{len(exact)} node MIQPs in the greedy arm's search")
    model, _ = model_of(data)
    if a.arm != "SB":                              # every false cabinet line, certified as the method certifies its lines
        import wrong_cert_check as W
        found, bad = W.false_cabinets(f, seen.get("lines", tree))
        false = W.certify_all(seen.get("m", model), found, bad, f.n, 60.)
    tuned = {}
    if a.days in (5, 6, 8) and not a.hidden:
        import builder_tol as BT
        g = BT.geometry(data["P"], data["Q"], data["Y"], data["V0sq"])
        tuned = {b: [list(C) for C in BT.tuned(g, b, t)] for b, t in tolerances(a.days).items()}
    row.update(case=a.case, days=a.days, arm=a.arm, noise=a.noise, start=f.start, hidden=a.hidden, false_cabinets=false,
               tuned_builders=tuned, data_md5=digest(data["P"], data["Q"], data["Y"], data["V0sq"]),
               H=dict(found=None if a.hidden else float(score(model, tree)),
                      true=None if a.hidden else float(score(model, truth))),
               evidence=[] if a.hidden else [[list(C), float(score(model, [B for B in truth if B != C])-score(model, truth))]
                                             for C in truth],
               budget=dict(used=a.budget, shortened=cut))
    save(D/"row.json", row)
    return ["row.json"]


# ------------------------------------------------------------------ the pinned tools as steps
def tool(D, step, args, marker=None, never=None, span16=False, budget=False, eta=True):
    """A tool of the checkout as a step of its own: its log D/step.log; skipped when D/step.ok says it finished."""
    ok = D/f"{step}.ok"
    if ok.exists():
        return
    env = dict(os.environ, PTID_PENALTY="p2", PTID_P0_STRICT="1", PYTHONDONTWRITEBYTECODE="1")
    env.pop("PTID_ETA_HOURS", None)
    if eta:
        env["PTID_ETA_HOURS"] = os.environ.get("PIPE_ETA", "120")       # 24 x the ordinary days before the probing (PLAN_LONG.md: 240)
    env["PIPE_BUDGET"] = "1" if budget else "0"
    script, args = tools()/args[0], list(map(str, args[1:]))
    cmd = [sys.executable, "-B", *([WRAPPER] if span16 else []), str(script), *args]
    log = D/f"{step}.log"
    with open(log, "w", encoding="utf-8") as fh:
        print(subprocess.list2cmdline(cmd), file=fh, flush=True)
        rc = subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env)
    text = log.read_text(encoding="utf-8", errors="replace")
    if rc < 0 or "MemoryError" in text or "BrokenProcessPool" in text:
        raise RuntimeError(f"{step} was cut off (exit {rc}): {text[-600:]}")
    need("Traceback (most recent call last)" not in text and rc == 0, f"{step}: exit {rc}: {text[-1500:]}")
    need(marker is None or marker in text, f"{step}: no {marker!r}: {text[-1500:]}")
    need(never is None or not re.search(never, text, re.M), f"{step}: {never!r} found: {text[-1500:]}")
    ok.write_text("ok\n")


def fresh(D, step, *outputs):
    """Outputs of a step that did not finish are removed before it runs again."""
    if not (D/f"{step}.ok").exists():
        for x in outputs:
            Path(D/x).unlink(missing_ok=True)


def start(a, D):
    pool, layout, draw, seed = parts(a.case)
    need(seed in SEEDS, f"refused: {a.case}")
    fresh(D, "start", "start.jsonl")
    # the real feeders' searches (start and day end) have the run budget of their x + 0 runs; the main cases' have none
    tool(D, "start", ["day_replay.py", "starts", f"cases:dev:{layout}:{seed}:{max(2, draw+1)}:WGT",
                      D/"start.jsonl", 1, 1, a.case, "--days", 6], "1 starts to rebuild", span16=a.span16, budget=a.span16)
    r, = rows(D/"start.jsonl")
    need(name_of(r) == a.case, "another case's start")
    tool(D, "start_check", ["preflight.py", "rows", D/"start.jsonl", "--step", "start", "--passive-days", 5, "--expect", 1,
                            "--start-arm", "WGT", "--commit", PIN], "PREFLIGHT PASSED rows", span16=a.span16)
    return ["start.jsonl"]


def nothing_to_ask(path):
    """A day without any order: right only when no question was open in any hour."""
    r, = rows(path)
    H = r["splits"]["1"]["days"][0]["hourly"]
    if any(h["order"] for h in H):
        return False
    need(len(H) == 24 and not any(h["open"] for h in H), "questions were open, but the day has no order")
    return True


def day(a, D):
    kind = "psi" if a.kind in VALUE else a.kind
    if not (D/"from.jsonl").exists():
        r, = [x for x in rows(a.start) if name_of(x) == a.case]
        need(parts(a.case)[3] in SEEDS and r["budget"]["value"] == 20000. and r["refit_arm"] == "WGT", "not PROP's start")
        if kind == "psi":
            r = dict(r, budget=dict(r["budget"], value=VALUE[a.kind]))
        save(D/"from.jsonl", r)
    src = D/"from.jsonl"
    if kind == "noord":
        fresh(D, "noord", "from_noord.jsonl")
        tool(D, "noord", ["noord_starts.py", src, D/"from_noord.jsonl"], "1 NOORD starts")
        src = D/"from_noord.jsonl"
    check = lambda *end: ["preflight.py", "rows", D/"day.jsonl", "--step", "day", "--passive-days", 5, "--expect", 1, "--kind",
                          kind, "--start-arm", "WGT", "--day-arm", "VAL0", "--commit", PIN, *end]
    fresh(D, "day", "day.jsonl")
    tool(D, "day", ["day_replay.py", src, D/"day.jsonl", 1, 1, a.case, D3, "--arm", "VAL0"], "1 days to replay",
         "not replayed|abandoned|missing data", a.span16)
    tool(D, "day_check", check(), "PREFLIGHT PASSED rows", span16=a.span16)
    if kind == "noord":
        tool(D, "noord_check", ["noord_check.py", D/"day.jsonl", "--live", "--expect", 1], span16=a.span16)
    # PROP orders nothing when it has nothing to ask (first seen on A2p2_1 seed 86: an exact start, no question in any hour)
    empty = nothing_to_ask(D/"day.jsonl") if kind != "noord" else True
    tool(D, "participants", ["participants_check.py", D/"day.jsonl", "--expect", 1, *(["--no-orders"] if empty else [])],
         "PARTICIPANTS CHECK PASSED", span16=a.span16)
    tool(D, "world", [HERE/"same_world.py", D/"day.jsonl", D/"world.json", *(["--ref", a.ref] if a.ref else [])], "SAME WORLD",
         span16=a.span16)
    fresh(D, "dual", "end.json")
    tool(D, "dual", ["leader_fixed.py", D/"end.json", D/"day.jsonl", "--dual", "--arms", "D", "--loop-arm", "WG", "--dual-limits",
                     "WGT", "--certs", "--whole-tree", "--audit", "--workers", 1], span16=a.span16, budget=a.span16)
    tool(D, "dual_check", check("--end", D/"end.json", "--loop-arm", "WG", "--dual-limits", "WGT"), "PREFLIGHT PASSED rows",
         span16=a.span16)
    tool(D, "wrong", ["wrong_cert_check.py", D/"day.jsonl", "--workers", 1], "0 Algorithm 1 rows, 1 probing rows",
         r"^\s*skipped: ", a.span16)
    return ["day.jsonl", "end.json", "wrong.log", "world.json"]


# ------------------------------------------------------------------ transfer
def transfer(a, D):
    if (D/"row.json").exists():
        return ["row.json"]
    need(os.environ.get("PTID_ETA_HOURS") == "120", "a probed day needs PTID_ETA_HOURS=120")
    import builder_tol as BT
    import probed_baselines as PB
    from ptid.method.builders import NAMES, builder_trees
    from ptid.runs import main_cases as mc
    install(a.span16)
    r, = [x for x in rows(a.rows) if name_of(x) == a.case]
    S = r["splits"]["1"]
    need(S["hours"] == 144 and len(S["days"]) == 1 and parts(a.case)[3] in SEEDS, "not a 5 + 1 day")
    f = PB.case(a.case, 6, mc.pf_of(S))
    data = PB.probed_data(f, S)
    g = BT.geometry(data["P"], data["Q"], data["Y"], data["V0sq"])
    out = dict(case=a.case, source=str(a.rows), baseline=S.get("baseline") and {k: S["baseline"][k] for k in ("rule", "rep")},
               data_md5=digest(data["P"], data["Q"], data["Y"], data["V0sq"]),
               builders={n: [list(C) for C in t] for n, t in
                         zip(NAMES, builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None))},
               tuned_builders={b: [list(C) for C in BT.tuned(g, b, t)] for b, t in tolerances(6).items()})
    if a.sb:
        row = PB.job(r, 6, 1, Path(a.rows).name, "mid")
        need(row["penalty"]["kind"] == "p2" and row["penalty"]["eta_hours"] == 120, f"penalty {row['penalty']}")
        out["sb"] = {k: row["arms"]["SB"][k] for k in ("tree", "f1", "extra", "found", "stop", "seconds", "solve_log")}
        out.update(penalty=row["penalty"], code=row["code"])
        need(all(sorted(map(tuple, row["builder_trees"][n])) == sorted(map(tuple, t)) for n, t in out["builders"].items()),
             "the builders differ between the two routes")
    save(D/"row.json", out)
    return ["row.json"]


# ------------------------------------------------------------------ the finished group
def final(D, plan):
    """Every job's outputs as recorded; x + 0 rows: settings; days: same start, budget and exogenous data as PROP's day."""
    P, seen, worlds = json.loads(Path(plan).read_text()), 0, {}
    for j in P["jobs"]:
        J = D/"jobs"/j["id"]
        m = json.loads((J/"done.json").read_text())
        need(m["job"] == j["id"] and m["commit"] == PIN and m["outputs"], f"{j['id']}: done.json")
        for x, h in m["outputs"].items():
            need(sha(J/x) == h, f"{j['id']}: {x} changed")
        if (J/"row.json").exists() and "arms" in (r := json.loads((J/"row.json").read_text())):
            pen, f = r["penalty"], r["feeder"]
            want = [(pen["kind"], "p2"), (pen["eta_hours"], None), (pen["N"], f["n"]*24*r["days"]), (r["code"]["dirty"], False),
                    (r["code"]["commit"][:7], PIN[:7]), (f["hours"], 24*r["days"]), (list(r["arms"]), [ARMS[r["arm"]]])]
            need(all(x == y for x, y in want), f"{j['id']}: {[w for w in want if w[0] != w[1]]}")
        if (J/"world.json").exists():
            w = json.loads((J/"world.json").read_text())
            need(worlds.setdefault(w["case"], w["sha256"]) == w["sha256"], f"{j['id']}: another world than the case's other day")
        seen += 1
    lines = []
    for p in sorted((D/"jobs").rglob("*")):
        if p.is_file() and not p.name.endswith((".ok", ".part")) and p.name != "job.log":
            lines.append(f"{sha(p)}  {p.relative_to(D).as_posix()}")
    (D/"SHA256SUMS").write_text("\n".join(lines)+"\n")
    print(f"GROUP CHECK PASSED: {seen} jobs, {len(lines)} files")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("what", choices=("x0", "start", "day", "transfer", "final"))
    p.add_argument("dir", type=Path)
    p.add_argument("case")
    p.add_argument("--days", type=int)
    p.add_argument("--arm", choices=ARMS)
    p.add_argument("--noise", type=float, default=1.)
    p.add_argument("--start-hour", type=int)
    p.add_argument("--budget", action="store_true")
    p.add_argument("--hidden")
    p.add_argument("--span16", action="store_true")
    p.add_argument("--kind", choices=("proposed", "noord", *VALUE))
    p.add_argument("--start")
    p.add_argument("--rows")
    p.add_argument("--ref")
    p.add_argument("--sb", action="store_true")
    a = p.parse_args(argv)
    t = time.time()
    try:
        if a.what == "final":
            return final(a.dir, a.case)
        a.dir.mkdir(parents=True, exist_ok=True)
        out = dict(x0=x0, start=start, day=day, transfer=transfer)[a.what](a, a.dir)
        save(a.dir/"done.json", dict(job=a.dir.name, commit=PIN, outputs={x: sha(a.dir/x) for x in out}, seconds=time.time()-t))
    except Wrong as e:
        print(f"WRONG: {e}", flush=True)
        return 3
    except AssertionError:                         # an assertion of the pinned code: repeating cannot help
        traceback.print_exc()
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
