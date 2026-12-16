"""The day-end decision rule on FIXED day data (the user, 2026-12-15). For each 5 + 1 day row of VAS (O4's
phaseO/o_x5_VAS_*.jsonl, seeds 81-83; phase P's p_x5_VAS_s8486.jsonl, seeds 84-86), rebuild VAS's own full-day data
from its logged hourly orders (probed_baselines.probed_data, as wrong_cert_check rebuilds a rung), check the rebuild
against the logged H of the new tree and of the refined leader, and weigh the same candidate trees by each rule:
  L0  the previous leader as it entered the day's end (on the day's leaves);
  T_L the previous leader with the existing polish (moves gaining more than m, node_probe2.PREV_POLISH);
  T_N the new tree of Algorithm 1 (the logged end_trace.new.final);
  T_R the previous leader after VAS's root swap and polish (the logged end_trace.prev.after_finish; no new solve);
  T_L3 (phase R, 2026-12-16) the previous leader with the polish at 1e-3, the tolerance of the new tree's polish.
The rules (m = node_probe2.KEEP_MARGIN, 4.6; a switch needs a fall in H above the margin, a tie keeps T_L):
  A  (VAL)    the lowest H of {T_L, T_N} against T_L at m: VAL's sequential rule, the same by construction;
  B  (VAL-0)  the lowest H of {T_L, T_N} against T_L at 0;
  C           the lowest H of {T_L, T_N, T_R} against T_L at m;
  D           the lowest H of {T_L, T_N, T_R} against T_L at 0;
  VAS         as logged (T_R kept unless T_N beats it by m);
  VAS-M       T_R only when it lies at least m below L0, else T_L; then kept unless T_N beats it by m;
  B3 (phase R) the lowest H of {T_L3, T_N} against T_L3 at 0: B with one polish tolerance at the day's end (the user:
              "Apply the same 1e-3 Polish tolerance to both the previous leader and the newly identified tree").
The first check (phaseP/LEADER_SWAP_CHECK.md, notes 5c9e3e5) used VAL, VAS and VAS-M; this version adds the four
rules A-D, T_L for every case, and with --certs the certificates of every candidate tree a rule or a margin in [0, m]
can pick where the rules differ ("affected" cases): node_probe2.outcome as the rows (certified true cabinet lines,
the row's `wrong`) and the full check (wrong_cert_check: every false cabinet line, certified as the method certifies).
Elsewhere every rule picks VAS's logged tree, and its logged outcome stands. --rows-out DIR writes each rule's rows
(VAS's day with the tree and its outcome replaced) as DIR/{rule}_{tag}.jsonl for the comparison scripts.
Read only. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/leader_fixed.py OUT.json ROWS [ROWS ...] [--certs] [--workers W]
        [--rows-out DIR --tag TAG]
leader_report.py reads OUT.json."""
import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

RULES = ("VAL", "VAS", "VAS-M", "A", "B", "C", "D", "B3")
FAMILIES = {"LN": ("L", "N"), "LNR": ("L", "N", "R")}     # A, B: {T_L, T_N}; C, D: {T_L, T_N, T_R}
CASES = {}


def choose(H, cands, margin, ref="L"):
    """The lowest-H candidate of `cands` when it lies more than `margin` below `ref`, else `ref` (a tie keeps it)."""
    best = min(cands, key=lambda k: (H[k], k != ref))
    return best if H[ref]-H[best] > margin else ref


def pick(H, m, changed):
    """Each rule's final candidate from the candidates' H (keys L0, L, N, R) and whether the root swap changed L0."""
    vasm = "R" if changed and H["L0"]-H["R"] >= m else "L"
    return {"VAL": "L" if H["L"] <= H["N"]+m else "N",
            "VAS": "R" if H["R"] <= H["N"]+m else "N",
            "VAS-M": vasm if H[vasm] <= H["N"]+m else "N",
            "A": choose(H, FAMILIES["LN"], m), "B": choose(H, FAMILIES["LN"], 0.),
            "C": choose(H, FAMILIES["LNR"], m), "D": choose(H, FAMILIES["LNR"], 0.),
            **({"B3": choose(H, ("L3", "N"), 0., ref="L3")} if "L3" in H else {})}     # phase R (with T_L3)


def breakpoints(H, m):
    """The margins in (0, m] at which a family's choice changes: each family's fall below T_L when it is in (0, m]."""
    out = set()
    for fam in FAMILIES.values():
        d = H["L"]-min(H[k] for k in fam)
        if 0 < d <= m:
            out.add(round(d, 6))
    return sorted(out)


def T(X):
    return [tuple(int(i) for i in C) for C in X]


def key(tree):
    from ptid.method.sets import canonical
    return tuple(sorted(tuple(C) for C in canonical(tree)))


def meters(tree, n):
    from ptid.method.sets import canonical
    return [list(C) for C in sorted(canonical(g for g in (tuple(i for i in C if i < n) for C in tree) if g))]


def meas(name, tree):
    """The tree's accuracy (on its meters): MAST meters kept, right paths (all, behind cabinets), cabinet lines exact,
    true and false lines, exact tree."""
    from probed_baselines import case
    from ptid.runs import main_cases as mc
    if name not in CASES:
        CASES[name] = case(name)
    f = CASES[name]
    T_ = [tuple(C) for C in tree]
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(T_, f)
    rb, nb = mc.right_paths(T_, f, behind)
    true = {tuple(C) for C in f.truth()[0]}
    got = {tuple(C) for C in T_}
    return dict(n=n, kept=n-mc.mast_metrics(T_, f)["mast_distance"], right=right, rb=rb, nb=nb,
                cabs=sum(tuple(rl) in got for rl in f.root_lines()), ncab=len(f.root_lines()),
                true=len(got & true), false=len(got-true), exact=int(got == true))


def certs(model, tree, f):
    """node_probe2.outcome's certificate fields (as the rows) and the full check's certified false cabinet lines."""
    from ptid.runs.node_probe2 import SECONDS, outcome
    from wrong_cert_check import certify_all, false_cabinets
    o = outcome(model, tree, f, SECONDS)
    lines, false = false_cabinets(f, tree)
    full = certify_all(model, lines, false, f.n, SECONDS) if false else []
    return o, dict(certified=int(sum(o["certified"])), found=int(sum(o["found"])), wrong=int(o["wrong"]),
                   false_cabinets=len(false), full_wrong=sum(x["decided"] for x in full),
                   full=[x for x in full if x["decided"]])


def job(row, with_certs):
    from day_replay import settings_of
    from probed_baselines import case, probed_data
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, node_probe2
    from ptid.runs.node_study import model_of
    t0 = time.perf_counter()
    settings_of(row)                                     # VAS's probing settings: m, the leader's polish at m
    S = row["splits"]["1"]
    d = S["days"][0]
    pv, nw = d["end_trace"]["prev"], d["end_trace"]["new"]
    f = case(row["feeder"], S["hours"]//24, mc.pf_of(S))
    data = probed_data(f, S)
    best = None
    for load in (False, True):                           # the model refit used (its gate's load is not logged)
        model, _ = model_of(data, load=load)
        if max(max(C) for C in T(nw["final"])) >= model.n:
            continue
        err = abs(float(node_probe2.score(model, T(nw["final"])))-nw["H"])
        if best is None or err < best[0]:
            best = (err, load, model)
    err_new, load, model = best
    score = lambda X: float(node_probe2.score(model, X))
    m = node_probe2.KEEP_MARGIN
    L0 = canonical(node_probe2.on_leaves(T(pv["before"]), model))
    TL, moves = node_probe2.polish(model, L0, model.n, node_probe2.PREV_POLISH)
    TL3, moves3 = node_probe2.polish(model, L0, model.n, 1e-3)       # phase R: the new tree's tolerance
    trees = {"L0": L0, "L": canonical(TL), "N": canonical(T(nw["final"])), "R": canonical(T(pv["after_finish"])),
             "L3": canonical(TL3)}
    H = {k: score(X) for k, X in trees.items()}
    rs = pv["root_swap"]
    changed = bool(rs.get("changed"))
    final = pick(H, m, changed)
    same = {k: [j for j in trees if key(trees[j]) == key(trees[k])] for k in trees}
    swap_s = sum(x.get("seconds", 0.) for x in d["end_trace"]["solve_log"] if x.get("step") == "prev_root_swap")
    rec = dict(feeder=row["feeder"], n=f.n, load=load, m=m, prev_polish=node_probe2.PREV_POLISH,
               err_new=round(err_new, 4), err_prev=round(abs(H["R"]-pv["H"]), 4),
               H={k: round(v, 3) for k, v in H.items()}, same=same, polish_L=len(moves), changed=changed,
               polish_L3=[dict(meter=x["meter"], gain=round(x["gain"], 3)) for x in moves3],
               root_swap=dict(status=rs.get("status"), gain=rs.get("gain"), need=rs.get("need"),
                              taken_out=len(rs.get("taken_out") or []), added=len(rs.get("line") or []),
                              node_seconds=round(swap_s, 1)),
               prev_seconds=pv.get("seconds"), final=final, breakpoints=breakpoints(H, m),
               trees={k: [list(C) for C in X] for k, X in trees.items()},
               logged_final_ok=meters(trees[final["VAS"]], f.n) == meters(T(d["tree"]), f.n))
    # the first check's fields (leader_report.py), unchanged in meaning
    rec.update(h_orig=round(H["L0"], 3), h_vas=round(pv["H"], 3), h_new=round(H["N"], 3), kept_vas=pv["kept"])
    if changed:
        rec.update(h_swapped=round(H["R"], 3), fall=round(H["L0"]-H["R"], 3), polish_vas=pv["polish"],
                   swapped_is_new=key(trees["R"]) == key(trees["N"]), h_val=round(H["L"], 3), polish_val=len(moves),
                   keep_val=final["VAL"] == "L")
    for r, k in (("VAL", "final_val"), ("VAS", "final_vas"), ("VAS-M", "final_vasm")):
        rec[k] = meters(trees[final[r]], f.n)
    # every candidate a rule or a margin in [0, m] can pick (affected: they are not all one tree), and T_L
    picks = {final[r] for r in RULES} | {choose(H, fam, mu) for fam in FAMILIES.values() for mu in (0., m)}
    rec["affected"] = len({key(trees[k]) for k in picks}) > 1
    can = picks | {"L"}
    rec["meas"] = {k: meas(row["feeder"], meters(trees[k], f.n)) for k in sorted(can | {"N", "R"})}
    rec["meas"].update({r: rec["meas"][final[r]] for r in RULES})
    rec["outcomes"] = {}
    if with_certs:
        logged = dict(certified=int(sum(d["certified"])), found=int(sum(d["found"])), wrong=int(d["wrong"]))
        rec["logged_certs"] = logged
        if rec["affected"]:
            done = {}
            for k in sorted(picks):
                kk = key(trees[k])
                if kk not in done:
                    done[kk] = certs(model, trees[k], f)
                rec["outcomes"][k] = done[kk]
    rec["seconds"] = round(time.perf_counter()-t0, 1)
    return rec


def rule_rows(rows, recs, out_dir, tag):
    """Each rule's rows: VAS's day with the rule's tree and its outcome where the rule's tree is not VAS's."""
    from ptid.runs.node_study import write_row
    for rule in ("A", "B", "C", "D", "VAS-M", "B3"):
        path = Path(out_dir)/f"{rule.replace('-', '')}_{tag}.jsonl"
        path.unlink(missing_ok=True)
        for row in rows:
            rec = recs[row["feeder"]]
            S = row["splits"]["1"]
            d = S["days"][0]
            k = rec["final"][rule]
            if key(T(rec["trees"][k])) != key(T(rec["trees"][rec["final"]["VAS"]])):
                o = rec["outcomes"][k][0]
                d = dict(d, **o, kept=k in ("L", "R", "L3"), day_end_rule=rule)
            else:
                d = dict(d, day_end_rule=rule)
            write_row(path, dict(row, splits={"1": dict(S, days=[d])},
                                 day_end_rule=f"{rule} on VAS's fixed day data (leader_fixed.py)"))


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("rows", nargs="+")
    ap.add_argument("--certs", action="store_true")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--rows-out")
    ap.add_argument("--tag", default="rules")
    a = ap.parse_args(argv)
    assert not a.rows_out or a.certs, "--rows-out needs --certs (a rule's own tree needs its own outcome)"
    rows = [json.loads(line) for p in a.rows for line in open(p, encoding="utf-8") if line.strip()]
    rows = list({r["feeder"]: r for r in rows}.values())         # a feeder once (the last row)
    rows.sort(key=lambda r: -int(r["feeder"].split("_n")[1].split("_")[0]))     # longest first
    out = {}
    with ProcessPoolExecutor(a.workers) as pool:
        for fut in as_completed([pool.submit(job, r, a.certs) for r in rows]):
            rec = fut.result()
            out[rec["feeder"]] = rec
            print(rec["feeder"], {k: rec[k] for k in ("H", "final", "affected", "logged_final_ok", "seconds")},
                  flush=True)
    out = {r["feeder"]: out[r["feeder"]] for r in sorted(rows, key=lambda r: r["feeder"])}
    json.dump(out, open(a.out, "w"), indent=0, default=lambda x: x.item() if hasattr(x, "item") else str(x))
    if a.rows_out:
        rule_rows(rows, out, a.rows_out, a.tag)
    print("written", a.out, len(out), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
