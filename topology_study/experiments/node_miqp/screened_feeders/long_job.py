"""More days of readings and more probing days on the two case studies, F101 and F34, scenario 0, load x 3 (PLAN_LONG.md), for remaining/jobqueue.py. PROP is unchanged.

  base OUT.jsonl                every case's data fingerprint, truth and microgrids (made on the PC)
  check BASE.jsonl WORKERS      every case built again on this machine and compared, and the chain's tests (long_test.py); no search
  run DIR KEY BASE.jsonl        PROP or SB on ordinary days; KEY: layout|0|days|arm (sf_job.py's run)
  start DIR CASE                PROP's tree after 10 ordinary days, for a chain
  day DIR CASE --kind noord|proposed --passive X --from START.jsonl|DAY1DIR ...       the next probing day of the chain that began after X ordinary days: --from is the start, or all its days so far
  audit DAY.jsonl OUT.json X DAY1.jsonl ...       (a step of `day`) the day replayed from the chain's own charge; its data against one world that runs through all the days
  final GROUPDIR PLAN.json      the finished group; writes SHA256SUMS
  plan FOLDER CODE OUTDIR       the groups LONGP (ordinary days), LONG5 and LONG10 (chains after 5 and 10 ordinary days)

A chain's day is remaining/multi_day.py's: it starts from PROP's tree at the end of the day before, and its history holds the chain's own days. long_tool.py carries every battery's charge."""

import json
import os
import sys
import time
import traceback
from dataclasses import replace
from pathlib import Path

import sf_job as S

FEEDERS, KIND = ("F101", "F34"), "S3M"
ORDINARY = dict(PROP=(6, 7, 8, 9, 11, 12, 13, 16, 20), SB=(5, 6, 7, 8, 9, 10, 11, 12, 13, 16, 20))       # PROP after 5 and 10 days: the chains' starts
CHAIN = {5: 5, 10: 3}                                                # ordinary days: probing days after them (the first one after 5 days is stored: X3MB)
RUN, START, DAY = dict(F101=2.6, F34=3.1), dict(F101=2.5, F34=3.0), dict(F101=2.8, F34=3.0)              # hours: SFML and X3MB
name = lambda x: f"main_edp_feeder_{x}{KIND}_0_n{S.METERS[x]}_s81"
S.cases = lambda: dict(LONGP=[(x+KIND, 0, d, a) for x in FEEDERS for a in ("PROP", "SB") for d in ORDINARY[a]])


# ------------------------------------------------------------------ the cases
def facts(x):
    """The microgrids and the hour's caps, which must be equal on every machine (the data themselves: sf_job.base)."""
    import numpy as np
    from ptid.runs import probe_cert as P
    from ptid.runs.node_study import BASE_KW, Simulator
    f = S.make(x+KIND, 0, 20)
    g, sim = f.mg(), Simulator(f)
    return dict(name=f.name, mg=[int(i) for i in np.flatnonzero(g[0])], sizes=[[round(float(v), 9) for v in a] for a in (g[1], g[3], g[4])],
                caps={str(d): round(float(P.order_cap(sim.hours(0, 24*d), f)*BASE_KW), 6) for d in range(5, 13)})


def base(out):
    S.base(out)
    Path(str(out)+".facts").write_text(json.dumps({x: facts(x) for x in FEEDERS}, indent=1), encoding="utf-8", newline="\n")


def check(basefile, workers):
    import long_test
    if S.check(basefile, workers) or json.loads(Path(basefile+".facts").read_text()) != json.loads(json.dumps({x: facts(x) for x in FEEDERS})):
        return 3
    for x in FEEDERS:
        long_test.main(x)
    return 0


# ------------------------------------------------------------------ a day of a chain
def tree(T):
    return sorted(tuple(sorted(C)) for C in T)


def start(D, case):
    import jobs as J
    layout = J.parts(case)[1]
    J.fresh(D, "start", "start.jsonl")
    J.tool(D, "start", ["day_replay.py", "starts", f"cases:dev:{layout}:81:2:WGT", D/"start.jsonl", 1, 1, case, "--days", 11], "1 starts to rebuild", span16=True, budget=True)
    r, = J.rows(D/"start.jsonl")
    J.need(J.name_of(r) == case, "another case's start")
    J.tool(D, "start_check", ["preflight.py", "rows", D/"start.jsonl", "--step", "start", "--passive-days", 10, "--expect", 1, "--start-arm", "WGT", "--commit", J.PIN],
           "PREFLIGHT PASSED rows", span16=True)
    return ["start.jsonl"]


def day(D, case, kind, X, source):
    import jobs as J
    noord, past = kind == "noord", source if source[0].is_dir() else []
    d = len(past)+1
    H = 24*(X+d)
    J.need(X in CHAIN and d <= CHAIN[X] and (past or X == 10), f"refused: day {d} after {X}")
    for k, p in enumerate(past):                  # the days before: finished, unchanged, of this chain
        m = json.loads((p/"done.json").read_text())
        J.need(m["commit"] == J.PIN and all(J.sha(p/x) == h for x, h in m["outputs"].items()), f"{p} changed")
        r, = J.rows(p/"day.jsonl")
        J.need(J.name_of(r) == case and bool(r.get("noord")) == noord and r["splits"]["1"]["hours"] == 24*(X+k+1), f"{p}: not day {k+1}")
    if past:
        first, = J.rows(past[0]/("from_noord.jsonl" if noord else "from.jsonl"))
        last = json.loads((past[-1]/"end.json").read_text())[case]
        J.need(last["ok_a"] and last["dual_limits"]["arm"] == "WGT", "the day before has no day end of PROP")
        S0, before = first["splits"]["1"], last["trees"]["D"]
        J.need(J.name_of(first) == case and S0["start"]["hours"] == 24*X, "another chain")
        st = dict(tree=before, undecided=[], hours=H-24, penalty=S0["start"]["penalty"], certified=[], after_day=d-1)
        first = dict(first, splits={"1": {**{k: v for k, v in S0.items() if k != "days"}, "start": st, "hours": H}})
    else:
        first, = J.rows(source[0])
        S0 = first["splits"]["1"]
        J.need(J.name_of(first) == case and first["budget"]["value"] == 20000. and first["refit_arm"] == "WGT" and S0["start"]["hours"] == 24*X, "not PROP's start")
        before, last = S0["start"]["tree"], None
    src = D/"from.jsonl"
    if not src.exists():
        J.save(src, first)
    logs = [str((p/"day.jsonl").resolve()) for p in past]

    def tool(*a, chained=True, **kw):
        os.environ.pop("PIPE_PAST", None)
        if chained and logs:
            os.environ["PIPE_PAST"] = os.pathsep.join(logs)
        J.tool(D, *a, span16=True, **kw)
    if noord and not past:
        J.fresh(D, "noord", "from_noord.jsonl")
        tool("noord", ["noord_starts.py", src, D/"from_noord.jsonl"], "1 NOORD starts")
        src = D/"from_noord.jsonl"
    J.fresh(D, "day", "day.jsonl", "view.jsonl")
    os.environ["PIPE_LEAD_END"] = "1"
    tool("day", ["day_replay.py", src, D/"day.jsonl", 1, 1, case, J.D3, "--arm", "VAL0"], "1 days to replay", "not replayed|abandoned|missing data")
    os.environ["PIPE_LEAD_END"] = "0"
    r, = J.rows(D/"day.jsonl")
    Q = r["splits"]["1"]
    J.need(Q["hours"] == H and Q["start"]["hours"] == H-24 and tree(Q["start"]["tree"]) == tree(before) and bool(r.get("noord")) == noord, "not the next day")
    J.need(abs(Q["penalty"]["eta"]-S0["start"]["penalty"]["eta"]) < 1e-12 and Q["penalty"]["eta_hours"] == 24*X, "another eta than the start's")
    # preflight.py knows the first day after X ordinary days only: it reads a later day as if it were the first (its hours, and the chain's start)
    J.save(D/"view.jsonl", dict(r, splits={"1": dict(Q, hours=24*(X+1), start=S0["start"])}))
    rows = lambda *end: ["preflight.py", "rows", D/"view.jsonl", "--step", "day", "--passive-days", X, "--expect", 1, "--kind", kind, "--start-arm", "WGT", "--day-arm", "VAL0", "--commit", J.PIN, *end]
    tool("day_check", rows(), "PREFLIGHT PASSED rows", chained=False)
    if noord:
        tool("noord_check", ["noord_check.py", D/"day.jsonl", "--expect", 1])
    empty = noord or J.nothing_to_ask(D/"day.jsonl")
    tool("participants", ["participants_check.py", D/"day.jsonl", "--expect", 1, *(["--no-orders"] if empty else [])], "PARTICIPANTS CHECK PASSED")
    tool("world", [Path(__file__).resolve(), "audit", D/"day.jsonl", D/"world.json", X, *logs], "SAME DATA", chained=False)
    J.fresh(D, "dual", "end.json")
    tool("dual", ["leader_fixed.py", D/"end.json", D/"day.jsonl", "--dual", "--arms", "D", "--loop-arm", "WG", "--dual-limits", "WGT", "--certs", "--whole-tree", "--audit", "--workers", 1], budget=True)
    tool("dual_check", rows("--end", D/"end.json", "--loop-arm", "WG", "--dual-limits", "WGT"), "PREFLIGHT PASSED rows", chained=False)
    tool("wrong", ["wrong_cert_check.py", D/"day.jsonl", "--workers", 1], "0 Algorithm 1 rows, 1 probing rows", r"^\s*skipped: ")
    return ["from.jsonl", *(["from_noord.jsonl"] if noord and not past else []), "day.jsonl", "end.json", "wrong.log", "world.json"]


def audit(path, out, X, *before):
    """The chain's day: its log replayed from the charge the days before left (P1.3's checker: readings, noise, deliveries, payments); its data against one world through all the days; without orders
    they are the ordinary days. OUT: the digest of what no order can change (the charge is left out: orders change it), which the two chains share."""
    import jobs as J
    import long_test as T
    import long_tool as L
    import noise_gate as G
    import numpy as np
    import probed_baselines as PB
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator, join
    X, R = int(X), [J.rows(p)[0] for p in (*before, path)]
    r, d = R[-1], len(R)
    Q, H = r["splits"]["1"], 24*(X+d)
    J.need(Q["hours"] == H and len({z["feeder"] for z in R}) == 1, "not the chain's next day")
    f = PB.case(r["feeder"], H//24, mc.pf_of(Q))
    T.X = X
    whole, ends = T.straight(f, R)                 # one world, before the chain is installed
    if r.get("noord"):
        sim = Simulator(f)
        quiet = sim.hours(0, 24*X)
        for h in range(24*X, H):
            quiet = join(quiet, sim.hours(h, 1))
        J.need(all(np.array_equal(whole[k], quiet[k]) for k in quiet), "the days without orders are not the ordinary days")
    L.carry(R[:-1], X)
    G.START, G.END = H-24, H
    fields, *_ = G.replay(r)
    J.need(d == 1 or np.array_equal(fields["soc"], ends[-2]), "the day does not start with the charge the day before left")
    soc = fields.pop("soc")
    if d > 1:
        L.past(R[:-1], X)
    data = PB.probed_data(f, Q)
    J.need(whole.keys() == data.keys() and all(np.array_equal(whole[k], data[k]) for k in whole), "another history")
    J.save(out, dict(case=f"{r['feeder']} {X}+{d}", fields=len(fields), sha256=G.digest(fields), charge=[round(float(v), 6) for v in soc], data_md5=J.digest(*(whole[k] for k in ("P", "Q", "Y", "V0sq")))))
    print(f"SAME DATA {r['feeder']} day {d} after {X}: {H} hours, world {G.digest(fields)[:12]}")


# ------------------------------------------------------------------ the finished groups
def final(D, path):
    import jobs as J
    P = json.loads(Path(path).read_text())
    if P["group"] == "LONGP":
        return S.final(D, path)
    J.final(D, path)                              # digests, commit, and one world for the two chains' same day
    n = 0
    for j in P["jobs"]:
        F = D/"jobs"/j["id"]
        if j["cmd"][3] != "day":
            continue
        r, = J.rows(F/"day.jsonl")
        e, Q = json.loads((F/"end.json").read_text())[r["feeder"]], r["splits"]["1"]
        H = Q["days"][0]["hourly"]
        J.need(all(e["trees"].get(t) is not None for t in ("D", "N:every", "L:every")) and e["why"]["D"]["path"] and e["cert_source"]["D"] is not None, f"{j['id']}: an incomplete DUAL end")
        J.need(len(H) == 24 and ("proposed" in j["cmd"] or not any(h["order"] for h in H)), f"{j['id']}: hours or orders")
        J.need("RUN BUDGET: node MIQPs have" not in (F/"day.log").read_text(encoding="utf-8", errors="replace"), f"{j['id']}: a shortened day")
        n += 1
    print(f"LONG CHECK PASSED: {n} days")


def plan(folder, code, outdir):
    import plan as P
    env = {"PYTHONPATH": f"{code}/topology_study:{code}/topology_study/experiments/node_miqp/diagnostics:{folder}", "PTID_PENALTY": "p2", "PYTHONDONTWRITEBYTECODE": "1", "PIPE_REPAIR": "1",
           "PIPE_COMMIT": os.environ["PIPE_COMMIT"]}
    me, G = [P.PY, "-B", f"{folder}/long_job.py"], dict(LONG5=[], LONG10=[], LONGP=[])
    for x, k, d, a in S.cases()["LONGP"]:
        G["LONGP"].append(dict(id=f"{a}{d}_{x}_{k}", cmd=[*me, "run", "@DIR", f"{x}|{k}|{d}|{a}", f"{folder}/long_base.jsonl"], needs=[], hours=RUN[x[:-3]] if a == "PROP" else .2, gb=P.gb(S.METERS[x[:-3]], d)))
    for X, last in CHAIN.items():
        for x in FEEDERS:
            at = lambda q, d: f"{P.RUNS}/PIPE/X3MB/jobs/{q}_{x}{KIND}_0" if (X, d) == (5, 1) else f"@GROUP/jobs/{q}_{x}_{X}p{d}"
            if X == 10:
                G["LONG10"].append(dict(id=f"start_{x}", cmd=[*me, "start", "@DIR", name(x)], needs=[], hours=START[x], gb=P.gb(S.METERS[x], 10)))
            for q in ("proposed", "noord"):
                for d in range(1 if X == 10 else 2, last+1):
                    needs = [f"start_{x}"] if d == 1 else [] if (X, d) == (5, 2) else [f"{q}_{x}_{X}p{d-1}"]
                    G[f"LONG{X}"].append(dict(id=f"{q}_{x}_{X}p{d}", needs=needs, hours=DAY[x], gb=P.gb(S.METERS[x], X+d), cmd=[
                        *me, "day", "@DIR", name(x), "--kind", q, "--passive", str(X), "--from", *([f"@GROUP/jobs/start_{x}/start.jsonl"] if d == 1 else [at(q, e) for e in range(1, d)])]))
    for (g, J), priority in zip(G.items(), (10, 20, 30)):
        (Path(outdir)/f"{g}.json").write_text(json.dumps(dict(group=g, priority=priority, after=[], env=env, jobs=J, final=[*me, "final", "@GROUP", f"{P.RUNS}/PIPE/plan/{g}.json"]), indent=1), encoding="utf-8")
        print(f"{g:7s} {len(J):3d} jobs {sum(j['hours'] for j in J):6.1f} job-h, largest {max(j['gb'] for j in J):.1f} GB")


def main(a):
    if a[0] in ("base", "check", "plan", "audit"):
        return dict(base=base, check=check, plan=plan, audit=audit)[a[0]](*a[1:])
    os.environ["PIPE_WRAPPER"] = str(Path(__file__).resolve().parent/"long_tool.py")
    if a[0] == "run":
        return S.main(a)
    import jobs as J
    D, t = Path(a[1]), time.time()
    try:
        if a[0] == "final":
            return final(D, a[2])
        J.need(a[0] in ("start", "day") and a[2] in [name(x) for x in FEEDERS] and os.environ.get("PIPE_REPAIR") == "1", f"not a job of this plan: {a}")
        D.mkdir(parents=True, exist_ok=True)
        if a[0] == "start":
            os.environ["PIPE_ETA"] = "240"
            out = start(D, a[2])
        else:
            J.need(a[3] == "--kind" and a[4] in ("proposed", "noord") and a[5] == "--passive" and a[7] == "--from" and len(a) > 8, "arguments")
            os.environ.update(PIPE_ETA=str(24*int(a[6])), LONG_PASSIVE=a[6])
            out = day(D, a[2], a[4], int(a[6]), [Path(p) for p in a[8:]])
        J.save(D/"done.json", dict(job=D.name, commit=J.PIN, outputs={x: J.sha(D/x) for x in out}, seconds=time.time()-t))
    except J.Wrong as e:
        print("WRONG:", e, flush=True)
        return 3
    except AssertionError:                         # wrong data: repeating cannot help
        traceback.print_exc()
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
