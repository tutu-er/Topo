"""Probing days 2 and 3 of the real feeders' chains (PLAN_REMAINING.md section 13; the user, 2026-12-24: "Yes, test it").
Every day runs as the first one did (jobs.py day: the pinned tools, PROP's settings), with three differences:

  start     PROP's tree at the end of the day before (end.json, tree D), not the 5 + 0 tree. PROP has no decided step, so no
            question is handed on.
  history   what the tools read as the hours before the day is the 5 passive days and then the chain's own probing days as they
            ran (past: Simulator.hours from hour 0; probe_cert.rebuild_day delivers the logged orders again). The participants
            start each day anew, as in probe_cert.split_rung, the method's own loop over several days. eta stays that of the 5
            passive days (PTID_ETA_HOURS=120).
  day end   the day's own search (arm VAL0, limits of 240 s) is left out (lead_end). It only served the check of the first
            tests; PROP's day end is leader_fixed.py --dual, which starts from the day's leading tree and from its own search.

  python multi_day.py day DIR CASE --kind proposed|noord --past DAY1DIR [DAY2DIR]     one more day after those
  python edp_span16.py multi_day.py check DAY.jsonl OUT.json DAY1.jsonl [DAY2.jsonl]
        the data are those of the unpatched code for several days (probed_baselines.probed_data), bit for bit; without orders
        they are the passive days; and the digest of what no order can change (same_world.py), which the two chains share

edp_span16.py installs past() for PIPE_PAST=DAY1.jsonl:DAY2.jsonl and lead_end() for PIPE_LEAD_END=1."""

import argparse
import json
import os
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import jobs as J  # noqa: E402

PASSIVE = 120


# ------------------------------------------------------------------ the two changes inside the tools
def past(paths=None):
    """Simulator.hours from hour 0 over more than the passive hours: these, then the chain's logged days."""
    from ptid.runs import households, node_study as ns, probe_cert as P
    R = [J.rows(p)[0] for p in (paths or os.environ["PIPE_PAST"].split(os.pathsep))]
    plain, end = ns.Simulator.hours, PASSIVE+24*len(R)

    def hours(self, first, count, order=None, order_q=None):
        if first or count <= PASSIVE:
            return plain(self, first, count, order, order_q)
        assert order is None and order_q is None and count >= end, f"{count} hours asked of a chain with {end}"
        data = plain(self, 0, PASSIVE)
        for d, r in enumerate(R):
            S = r["splits"]["1"]
            assert r["feeder"] == self.f.name and S["hours"] == PASSIVE+24*(d+1), f"{r['feeder']}: not day {d+1} of {self.f.name}"
            data = P.rebuild_day(self.f, self, data, PASSIVE+24*d, S["days"][0]["hourly"], households.kind_of(S["switches"]))
        return data if count == end else ns.join(data, plain(self, end, count-end))
    ns.Simulator.hours = hours
    return plain


def lead_end():
    """The day end of day_replay without its search: refit gets the day's leading tree as the search's result."""
    from ptid.runs import node_probe2 as N
    old = N.refit

    def refit(data, seconds=N.SECONDS, prev=None, undecided=None, search=None):
        assert prev is not None and search is None and not N.ST.loop_polish and not N.ST.decided_step, "not a day's end under VAL0"
        model, load = N.model_of(data)
        T = [tuple(C) for C in N.on_leaves(prev, model)]
        return old(data, seconds, prev, undecided, (dict(gate=dict(load=load), lines=T, tree=T), 0., []))
    N.refit = refit


# ------------------------------------------------------------------ the check of a day's data
def check(day, out, *before):
    import noise_gate as G
    import numpy as np
    import probed_baselines as PB
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator, join
    R = [J.rows(p)[0] for p in (*before, day)]
    r, d = R[-1], len(R)
    S, H = r["splits"]["1"], PASSIVE+24*d
    J.need(S["hours"] == H and len(S["days"]) == 1 and len({x["feeder"] for x in R}) == 1, "not the chain's next day")
    f = PB.case(r["feeder"], H//24, mc.pf_of(S))
    whole = PB.probed_data(f, dict(S, days=[x["splits"]["1"]["days"][0] for x in R]))       # the code's own loop over the days
    G.START, G.END = H-24, H
    fields, *_ = G.replay(r)                      # the day's readings, noise, deliveries; its history here: without orders
    if r.get("noord"):
        sim = Simulator(f)
        quiet = sim.hours(0, PASSIVE)
        for h in range(PASSIVE, H):
            quiet = join(quiet, sim.hours(h, 1))
        J.need(all(np.array_equal(whole[k], quiet[k]) for k in quiet), "the days without orders are not the passive days")
    past(before)
    chained = PB.probed_data(f, S)
    J.need(whole.keys() == chained.keys() and all(np.array_equal(whole[k], chained[k]) for k in whole), "another history")
    J.save(out, dict(case=f"{r['feeder']} day {d}", fields=len(fields), sha256=G.digest(fields),
                     data_md5=J.digest(*(whole[k] for k in ("P", "Q", "Y", "V0sq")))))
    print(f"SAME DATA {r['feeder']} day {d}: {H} hours, world {G.digest(fields)[:12]}")


# ------------------------------------------------------------------ one more day
def lines(T):
    return sorted(tuple(sorted(C)) for C in T)


def day(a, D):
    d, H = len(a.past)+1, PASSIVE+24*(len(a.past)+1)
    J.need(J.parts(a.case)[3] == 81 and J.parts(a.case)[1].startswith("F") and d in (2, 3), f"refused: {a.case}, day {d}")
    noord = a.kind == "noord"
    for k, p in enumerate(a.past):                # the days before: finished, unchanged, of this chain
        m = json.loads((p/"done.json").read_text())
        J.need(m["commit"] == J.PIN and all(J.sha(p/x) == h for x, h in m["outputs"].items()), f"{p} changed")
        r, = J.rows(p/"day.jsonl")
        J.need(J.name_of(r) == a.case and bool(r.get("noord")) == noord and r["splits"]["1"]["hours"] == PASSIVE+24*(k+1), f"{p}: not day {k+1}")
    first, = J.rows(a.past[0]/("from_noord.jsonl" if noord else "from.jsonl"))
    last = json.loads((a.past[-1]/"end.json").read_text())[a.case]
    J.need(last["ok_a"] and last["dual_limits"]["arm"] == "WGT", "the day before has no day end of PROP")
    S0 = first["splits"]["1"]
    if not (D/"from.jsonl").exists():
        st = dict(tree=last["trees"]["D"], undecided=[], hours=H-24, penalty=S0["start"]["penalty"], certified=[], after_day=d-1)
        J.save(D/"from.jsonl", dict(first, splits={"1": {**{k: v for k, v in S0.items() if k != "days"}, "start": st, "hours": H}}))
    before = [str((p/"day.jsonl").resolve()) for p in a.past]

    def tool(*x, chained=True, **kw):
        os.environ.pop("PIPE_PAST", None)
        if chained:
            os.environ["PIPE_PAST"] = os.pathsep.join(before)
        J.tool(D, *x, span16=True, **kw)
    J.fresh(D, "day", "day.jsonl", "view.jsonl")
    os.environ["PIPE_LEAD_END"] = "1"
    tool("day", ["day_replay.py", D/"from.jsonl", D/"day.jsonl", 1, 1, a.case, J.D3, "--arm", "VAL0"], "1 days to replay",
         "not replayed|abandoned|missing data")
    os.environ["PIPE_LEAD_END"] = "0"
    r, = J.rows(D/"day.jsonl")
    S = r["splits"]["1"]
    J.need(S["hours"] == H and S["start"]["hours"] == H-24 and lines(S["start"]["tree"]) == lines(last["trees"]["D"]), "not the next day")
    J.need(abs(S["penalty"]["eta"]-last["penalty"]["eta"]) < 1e-12, "another eta than the first day's")
    # preflight.py knows days after 5 passive days only: it reads this day as if it were the first (its hours, and the 5 + 0 start)
    J.save(D/"view.jsonl", dict(r, splits={"1": dict(S, hours=PASSIVE+24, start=S0["start"])}))
    rows = lambda *end: ["preflight.py", "rows", D/"view.jsonl", "--step", "day", "--passive-days", 5, "--expect", 1, "--kind", a.kind,
                         "--start-arm", "WGT", "--day-arm", "VAL0", "--commit", J.PIN, *end]
    tool("day_check", rows(), "PREFLIGHT PASSED rows", chained=False)
    if noord:
        tool("noord_check", ["noord_check.py", D/"day.jsonl", "--expect", 1])
    empty = noord or J.nothing_to_ask(D/"day.jsonl")
    tool("participants", ["participants_check.py", D/"day.jsonl", "--expect", 1, *(["--no-orders"] if empty else [])],
         "PARTICIPANTS CHECK PASSED")
    tool("world", [HERE/"multi_day.py", "check", D/"day.jsonl", D/"world.json", *before], "SAME DATA", chained=False)
    J.fresh(D, "dual", "end.json")
    tool("dual", ["leader_fixed.py", D/"end.json", D/"day.jsonl", "--dual", "--arms", "D", "--loop-arm", "WG", "--dual-limits", "WGT",
                  "--certs", "--whole-tree", "--audit", "--workers", 1], budget=True)
    tool("dual_check", rows("--end", D/"end.json", "--loop-arm", "WG", "--dual-limits", "WGT"), "PREFLIGHT PASSED rows", chained=False)
    tool("wrong", ["wrong_cert_check.py", D/"day.jsonl", "--workers", 1], "0 Algorithm 1 rows, 1 probing rows", r"^\s*skipped: ")
    return ["from.jsonl", "day.jsonl", "end.json", "wrong.log", "world.json"]


def main(argv):
    if argv[0] == "check":
        return check(*argv[1:])
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("what", choices=("day",))
    p.add_argument("dir", type=Path)
    p.add_argument("case")
    p.add_argument("--kind", choices=("proposed", "noord"), required=True)
    p.add_argument("--past", type=Path, nargs="+", required=True)
    a = p.parse_args(argv)
    t = time.time()
    try:
        J.need(os.environ.get("PIPE_REPAIR") == "1", "the real feeders need PIPE_REPAIR=1")
        a.dir.mkdir(parents=True, exist_ok=True)
        out = day(a, a.dir)
        J.save(a.dir/"done.json", dict(job=a.dir.name, commit=J.PIN, outputs={x: J.sha(a.dir/x) for x in out}, seconds=time.time()-t))
    except J.Wrong as e:
        print(f"WRONG: {e}", flush=True)
        return 3
    except AssertionError:
        traceback.print_exc()
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
