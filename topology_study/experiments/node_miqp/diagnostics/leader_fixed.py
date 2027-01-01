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
Phase R's second part (2026-12-16; EXPERIMENTS.md, R4 and R5a): --r4 runs instead the day-end arms of `R4_ARMS`
(B = VAL0's end, B3, R4A, R4B, R4C: the final leader check, the end climb and the leader's polish each at m or 0 /
1e-3, `r4_steps`) on the fixed day data, with the pre-registered reproduction checks (a)-(c) (`job_r4`); --arms R4C
re-ends R3's day arms (R5a), each row under its own overrides. --rows-out then writes each arm's rows as
DIR/{arm}_{tag}.jsonl, the day's tree and outcome replaced where the arm's tree is not the logged one.
Amended 2026-12-16 (the user, after R4): --arms R4W, R4C's steps with the end climb's rivals priced by Algorithm 1's
wide-node price (`climb_priced`, `edit_price`); R5a with --arms B,B3,R4C, where (1) at m on an S arm's rows is redone
from the rebuilt rivals (`check_at`; check (d) fails when the own check switched by m or less).
Read only. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/leader_fixed.py OUT.json ROWS [ROWS ...] [--certs] [--workers W]
        [--rows-out DIR --tag TAG] [--r4 [--arms B,B3,R4A,R4B,R4C,R4W]] [--only FEEDER,...]
        [--dual [--arms D] [--loop-arm WG] [--certs [--whole-tree]] [--audit] [--dual-limits WGT]]
leader_report.py reads OUT.json (the rules); phase R's report reads the --r4 records.
P0 (2026-12-18; EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0", D2 and D4), with --dual, both off by
default: --whole-tree reuses the x5 day's logged certificates only for an arm whose whole tree (the unmetered-load leaf
and the load decision included) is the day's tree (with that tree's full false-certificate check made here), and
certifies every other arm's tree itself (job_dual, cert_reuse, full_check);
--audit adds logging only (the solves with their gaps in H, WG's price terms: audit_terms)."""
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


def full_check(model, tree, f):
    """The full false-certificate check (D4; wrong_cert_check): every false cabinet line of the tree certified on the
    model, with the count certified (wrong) and those lines."""
    from ptid.runs.node_probe2 import SECONDS
    from wrong_cert_check import certify_all, false_cabinets
    lines, false = false_cabinets(f, tree)
    full = certify_all(model, lines, false, f.n, SECONDS) if false else []
    return dict(false_cabinets=len(false), full_wrong=sum(x["decided"] for x in full),
                full=[x for x in full if x["decided"]])


def certs(model, tree, f):
    """node_probe2.outcome's certificate fields (as the rows) and the full check's certified false cabinet lines."""
    from ptid.runs.node_probe2 import SECONDS, outcome
    o = outcome(model, tree, f, SECONDS)
    return o, dict(certified=int(sum(o["certified"])), found=int(sum(o["found"])), wrong=int(o["wrong"]),
                   **full_check(model, tree, f))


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


# ------------------------------------------------------------------ phase R's R4 and R5a (2026-12-16)
# The day's end at zero margin (EXPERIMENTS.md, phase R second part; phaseR/M_THEORY.md section 6). VAL0's day end is
#   (1) the final leader check after hour 24 (probe_cert.probe_day: the lowest-H tree of the day's question set
#       replaces the leader only when lower by LEAD_MARGIN),
#   (2) the end climb on all data (probe_cert.day_end: climb with step SWITCH_MARGIN),
#   (3) the previous leader's polish (PREV_POLISH; the new tree T_N is polished at 1e-3 by Algorithm 1's end step),
#   (4) the final choice, the lower H of T_L and T_N at margin 0 (a tie keeps T_L).
# Each arm sets (1)-(3); (4) is margin 0 in every arm. The day's question set at its end is the one its last rebuild
# made (the last hour logged `asked`, else the day's start), rebuilt here from the leader on that hour's data and
# checked against the logged gaps (targets.end) on all data.
R4_ARMS = ("B", "B3", "R4A", "R4B", "R4C")
TOL = 1e-3                  # the numerical tolerance in H (the new tree's polish, node_probe2.end_margin)


def solves(sol):
    """The node MIQPs of a step (search.SOLVES entries): how many proved (status 2) and stopped, and the stopped gaps."""
    stopped = [x for x in sol if x[2] != 2]
    return dict(proved=len(sol)-len(stopped), stopped=len(stopped),
                stopped_gaps=[x[3] for x in stopped][:10])


def r4_steps(m):
    """{arm: ((1) the final leader check's margin, (2) the end climb's step, (3) the leader's polish)} at margin m.
    R4W (amended 2026-12-16): R4C's steps with the end climb's rivals priced (R4_PRICE). Phase S (2026-12-17, the
    user's End Climb ablation): SIMPLE is B3 without the end climb, R4WN is R4-W without it (step None: no climb; the
    leader after the check goes to the polish as it is)."""
    return {"B": (m, m, m), "B3": (m, m, TOL), "R4A": (0., m, TOL), "R4B": (m, TOL, TOL), "R4C": (0., TOL, TOL),
            "R4W": (0., TOL, TOL), "SIMPLE": (m, None, TOL), "R4WN": (0., None, TOL)}


# R4-W (EXPERIMENTS.md, phase R second part, amended 2026-12-16; the user: "a near-zero day-end Climb threshold with the
# same wide-node penalty as Algorithm 1"): the end climb's one-edit rivals are compared at H plus Algorithm 1's
# wide-node price, gamma ln(2^c - c - 2) at nodes of c > K children (VAL0: node_gamma = prune_gamma = 0.5, K = 9).
R4_PRICE = {"R4W": .5}
K_WIDE = 9


def line_price(model, tree, C, gamma, K=K_WIDE):
    """Algorithm 1's wide-node price of line C in `tree` (H units), counted as prune counts it (main_cases.prune):
    c = the children of C's parent in the tree without C; gamma ln(2^c - c - 2) when c > K, else 0."""
    import math
    from ptid.method.sets import basis, canonical, children
    rest = [tuple(D) for D in tree if tuple(D) != tuple(C)]
    fam = canonical([*basis(model.leaves), *rest])
    parent = min((v for v in fam if set(C) < set(v)), key=len)
    c = len(children(fam, model.leaves)[parent])
    return gamma*math.log(2**c-c-2) if c > K else 0.


def edit_price(model, T, X, gamma, K=K_WIDE):
    """The structural price of the rival X of tree T, as Algorithm 1 charges it: the prices of the lines X adds (line
    generation, the pair swap) less those of the lines it removes (prune); 0 when X only changes lines (as many lines
    in both: a meter moved, a line resized or swapped, the load moved), as the polish and the node swap are unpriced."""
    lines = lambda Y: {tuple(C) for C in Y if 2 <= len(C) < model.leaves}
    t, x = lines(T), lines(X)
    if len(t) == len(x):
        return 0.
    return (sum(line_price(model, sorted(x), C, gamma, K) for C in x-t)
            - sum(line_price(model, sorted(t), C, gamma, K) for C in t-x))


def excluded_removals(h_T, removals, window, step):
    """Phase S, implementation check (a): the removals of a line that `questions` leaves out (plain H gap >= the
    window) although their priced gain beats the step. removals: {line: (H without it, its price: negative, the
    refund)}. Returns [(line, plain gap, refund, priced gain)] of those, the largest priced gain first."""
    out = []
    for L, (h, price) in removals.items():
        gap = h-h_T
        if gap >= window and -(gap+price) >= step:
            out.append((L, round(gap, 3), round(-price, 3), round(-(gap+price), 3)))
    return sorted(out, key=lambda x: -x[3])


def limit_hit(log, passes):
    """Phase S, implementation check (b): the climb ran all `passes` passes and its last pass took a move, which the
    returned rival set (built before that move) leaves out."""
    return len(log) >= passes and bool(log) and log[-1].get("moved", False)


def climb_priced(model, tree, seconds, up, gamma, K=K_WIDE):
    """probe_cert.climb with the rivals priced (R4-W): the same polish, the same rivals (`questions` within the window
    on plain H), and a move to the rival of the lowest H + edit_price when it beats the working tree by the step.
    gamma = 0 is probe_cert.climb itself (every price 0; phase S logs its passes this way, check (c) holds it to the
    logged climb). Returns (the rivals with the climbed tree as "T", a log per pass: the plain-H best rival and its gain
    and price, the priced best and its priced gain, whether it moved, and with gamma > 0 the removals the window left
    out although their priced gain beats the step: `excluded_removals`)."""
    from ptid.method.sets import canonical
    from ptid.runs import probe_cert as P
    step = P.SWITCH_MARGIN if P.STEADY else 0.
    within = P.M
    log = []
    for _ in range(P.CLIMB):
        tree, _ = P.polish(model, tree, model.n, max(step, 1e-3))
        trees, _ = P.questions(model, tree, seconds, within=within, up=up)
        H = {k: P.score(model, X) for k, X in trees.items()}
        price = {k: 0. if k == "T" else edit_price(model, trees["T"], X, gamma, K) for k, X in trees.items()}
        plain = min(H, key=H.get)
        best = min(H, key=lambda k: H[k]+price[k])
        moved = not (best == "T" or H["T"]-H[best]-price[best] < step)
        entry = dict(plain=plain, plain_gain=round(H["T"]-H[plain], 3), plain_price=round(price[plain], 3),
                     best=best, gain=round(H["T"]-H[best]-price[best], 3), price=round(price[best], 3), moved=moved)
        if gamma > 0.:
            hk = lambda X: tuple(sorted(tuple(C) for C in X))      # trees as keys (lists in, tuples out)
            T0, rivals = trees["T"], {hk(X) for X in trees.values()}
            rem = {}
            for L in T0:
                if 2 <= len(L) < model.leaves:
                    X = canonical(C for C in T0 if C != L)
                    if hk(X) not in rivals:
                        rem[tuple(L)] = (P.score(model, X), edit_price(model, T0, X, gamma, K))
            ex = excluded_removals(H["T"], rem, within, max(step, 1e-12))
            entry.update(excluded=len(ex), excluded_best=list(ex[0]) if ex else None)
        log.append(entry)
        if not moved:
            break
        tree = trees[best]
    return trees, log


def check_at(Hc, c1, own_lead, switched, gap_T):
    """(1), the final leader check, at margin c1 on a row whose own check used `own_lead` (R5a's B and B3 on the S
    arms). Hc: H of the logged leader ("T") and of the rebuilt rivals below it. Returns "T" (the logged leader), a
    rival's name, or None when it cannot be redone (check (d)): the own check switched by a gap of c1 or less, and
    the working tree before the switch is not logged."""
    if not switched:
        return choose(Hc, list(Hc), c1, ref="T")
    if own_lead >= c1 or gap_T is None or gap_T > c1:  # the own switch, by more than own_lead (or beyond the logged
        return "T"                                     # 2m), holds at c1
    return None


def last_build(hourly):
    """The probing hour of the day's last question set: the last hour logged `asked` (its rebuild used the data before
    that hour), 0 when the set the day's start built stood all day."""
    hs = [int(e["hour"]) for e in hourly if e.get("asked")]
    return max(hs) if hs else 0


def below(end):
    """The logged rivals that end the day below the leader: {name: gap < 0} of targets.end (gaps on all data)."""
    return {k: float(v) for k, v in (end or {}).items() if v < 0}


def own_settings(S):
    """A day_replay split's own overrides (phase R) as settings_of's tuples: ((name, value), ..., ("+switch",), ...)."""
    over = dict(S.get("overrides") or {})
    added_ = over.pop("added", []) or []
    return (*((k, v) for k, v in over.items()), *((f"+{a}",) for a in added_))


def climb_at(model, tree, step, seconds, up, window, gamma=0., log=None):
    """probe_cert.climb from `tree` with the working tree's step `step` (SWITCH_MARGIN, STEADY) and the questions'
    window (M; PLACE_MARGIN = window + ln 50); returns the climbed tree. climb_priced (gamma > 0: R4-W; gamma = 0:
    probe_cert.climb itself, phase S logs its passes), its passes appended to `log`."""
    import math
    from ptid.method.sets import canonical
    from ptid.runs import probe_cert as P
    old = (P.SWITCH_MARGIN, P.M, P.PLACE_MARGIN)
    P.SWITCH_MARGIN, P.M, P.PLACE_MARGIN = step, window, window+math.log(50)
    try:
        trees, passes = climb_priced(model, tree, seconds, up, gamma)
        if log is not None:
            log.extend(passes)
    finally:
        P.SWITCH_MARGIN, P.M, P.PLACE_MARGIN = old
    return canonical(trees["T"])


def job_r4(row, with_certs, arms=R4_ARMS):
    """R4 (and R5a) on one fixed day: the arms' day ends on the day's rebuilt data, with the reproduction checks
    (a) the refit's H of T_N and of the leader as logged, and the row's own day end giving the logged final,
    (b) every logged rival below the leader rebuilt (its name, and its gap to 0.01),
    (c) the end climb at the row's own step from the logged leader giving the logged climbed tree."""
    from day_replay import settings_of
    from probed_baselines import case, probed_data
    from ptid.method.sets import canonical, laminar
    from ptid.runs import households, main_cases as mc, node_probe, node_probe2, probe_cert as P
    from ptid.method import search
    from ptid.runs.node_study import M as M0, Simulator, model_of
    t0 = time.perf_counter()
    S = row["splits"]["1"]
    settings_of(row, own_settings(S))                    # the row's probing settings and its own phase R overrides
    own = dict(lead=P.LEAD_MARGIN, switch=P.SWITCH_MARGIN, window=P.M, prev=node_probe2.PREV_POLISH,
               keep=node_probe2.KEEP_MARGIN if node_probe2.ST.prev_margin else 0.,
               vas=node_probe2.ST.prev_root_swap)
    d = S["days"][0]
    tg, pv, nw = d["targets"], d["end_trace"]["prev"], d["end_trace"]["new"]
    f = case(row["feeder"], S["hours"]//24, mc.pf_of(S))
    data = probed_data(f, S)
    start = f.hours-24
    seconds = P.SECONDS
    # the refit's model (its gate's load is not logged: the one whose H of T_N matches)
    best = None
    for load in (False, True):
        model, _ = model_of(data, load=load)
        if max(max(C) for C in T(nw["final"])) >= model.n:
            continue
        err = abs(float(node_probe2.score(model, T(nw["final"])))-nw["H"])
        if best is None or err < best[0]:
            best = (err, model)
    err_new, mr = best
    sr = lambda X: float(node_probe2.score(mr, X))
    N = canonical(T(nw["final"]))
    L0 = canonical(node_probe2.on_leaves(T(pv["before"]), mr))      # the leader as it entered the refit (climbed)
    # (a) the row's own day end: VAS's (root swap and polish at m, kept unless T_N beats it by m) or VAL0's (B)
    if own["vas"]:
        own_final = T(pv["after_finish"]) if sr(T(pv["after_finish"])) <= sr(N)+own["keep"] else N
        err_prev = abs(sr(T(pv["after_finish"]))-pv["H"])
    else:
        TL = canonical(node_probe2.polish(mr, L0, mr.n, own["prev"])[0])
        own_final = TL if sr(TL) <= sr(N)+own["keep"] else N
        err_prev = abs(sr(TL)-pv["H"])
    ok_a = err_new <= .01 and err_prev <= .01 and meters(own_final, f.n) == meters(T(d["tree"]), f.n)
    # the day's load decision (probe_cert.probe_day: the gate at the start, or a start tree that holds the load)
    m0, load = model_of({k: v[:start] for k, v in data.items()})
    if not load and any(max(C) >= m0.n for C in T(S["start"]["tree"])):
        load = True
    mf, _ = model_of(data, load=load)                    # the hours' model on all data (targets.end's gaps)
    lead_tree = canonical(node_probe2.on_leaves(T(tg["lead_tree"]), mf))
    neg = below(tg.get("end"))
    rivals, ok_b, h_build, rebuild_solves = {}, True, None, None
    if neg:
        if tg.get("lead") != "T":                        # the last check already switched: the leader is the lowest
            ok_b = False
        else:
            h_build = last_build(d["hourly"])
            mh, _ = model_of({k: v[:start+h_build] for k, v in data.items()}, load=load)
            world = households.world(f, Simulator(f), start, households.kind_of(S.get("switches")))
            Th = canonical(node_probe2.on_leaves(lead_tree, mh))
            n0 = len(search.SOLVES)
            built, _ = P.questions(mh, Th, seconds, within=own["window"], up=world.rating()[0])
            rebuild_solves = solves(search.SOLVES[n0:])
            for j, Lu in enumerate(S["start"].get("undecided", []) if P.ATTACH else []):     # probe_cert.ask's
                X = node_probe2.on_leaves([*Th, tuple(int(i) for i in Lu["line"])], mh)      # attached rivals
                if X not in built.values() and laminar(X):
                    built[f"undecided {j}"] = X
            # "led j" (earlier leaders of the day) are not logged: such a rival is not rebuilt (check (b) fails)
            h_lead = float(node_probe2.score(mf, lead_tree))
            for k, g in neg.items():
                X = built.get(k)
                if X is None or abs(float(node_probe2.score(mf, canonical(node_probe2.on_leaves(X, mf))))-h_lead-g) > .01:
                    ok_b = False
                else:
                    rivals[k] = canonical(node_probe2.on_leaves(X, mf))
    # (1) at 0: the lowest H of the leader and the rebuilt rivals below it (a tie keeps the leader)
    Hc = {"T": float(node_probe2.score(mf, lead_tree)), **{k: float(node_probe2.score(mf, X)) for k, X in rivals.items()}}
    pick0 = choose(Hc, list(Hc), 0., ref="T")
    lead0 = lead_tree if pick0 == "T" else rivals[pick0]
    # (2) the end climb: probe_cert.day_end's model and participants
    me, ld = model_of(data)
    if not ld and any(max(C) >= me.n for C in lead_tree):
        me, _ = model_of(data, load=True)
    up_end = node_probe.participants(f)[0]
    on_e = lambda X: canonical(node_probe2.on_leaves(X, me))
    climbed_log = on_e(T(tg["climbed"]))
    cache, runs = {}, {}

    def climbed(lead, step, window, gamma=0.):
        k = (key(lead), round(step, 6), round(window, 6), gamma)
        if k not in cache:
            n0, t1, plog = len(search.SOLVES), time.perf_counter(), []
            cache[k] = climb_at(me, on_e(lead), step, seconds, up_end, window, gamma=gamma, log=plog)
            runs[k] = dict(solves(search.SOLVES[n0:]), seconds=round(time.perf_counter()-t1, 1),
                           **({"price": plog} if gamma > 0. else {}), passes=plog,     # phase S: every climb's passes
                           limit_hit=limit_hit(plog, P.CLIMB))
        return cache[k]

    ok_c = key(climbed(lead_tree, own["switch"], own["window"])) == key(climbed_log)
    steps = r4_steps(M0)
    trees, H, why, ok_d = {"N": N, "L0": L0}, {}, {}, True
    for arm in arms:
        c1, s2, p3 = steps[arm]
        g = R4_PRICE.get(arm, 0.)
        if c1 == 0.:
            check = pick0
        elif abs(c1-own["lead"]) < 1e-9:
            check = "T"
        else:                   # R5a: (1) at m on an S arm's rows (its own LEAD_MARGIN is not m): check (d)
            check = check_at(Hc, c1, own["lead"], tg.get("lead") != "T", (tg.get("end") or {}).get("T"))
            ok_d = ok_d and check is not None
        lead = rivals[check] if check in rivals else lead_tree
        lead_r = canonical(node_probe2.on_leaves(lead, mr))        # phase S: the leader after the check
        if s2 is None:          # phase S: no end climb (SIMPLE, R4WN)
            same_climb, cl = False, lead_r
        else:
            same_climb = (g == 0. and key(lead) == key(lead_tree) and abs(s2-own["switch"]) < 1e-9
                          and abs(M0-own["window"]) < 1e-9)
            cl = L0 if same_climb else canonical(node_probe2.on_leaves(climbed(lead, s2, M0, g), mr))
        t1 = time.perf_counter()
        TL, pmoves = node_probe2.polish(mr, cl, mr.n, p3)
        TL = canonical(TL)
        p_sec = round(time.perf_counter()-t1, 1)
        trees[f"{arm}:K"], trees[f"{arm}:C"], trees[f"{arm}:L"] = lead_r, cl, TL
        fin = "L" if sr(TL) <= sr(N) else "N"
        trees[arm] = TL if fin == "L" else N
        H[arm] = dict(L=round(sr(TL), 3), N=round(sr(N), 3), K=round(sr(lead_r), 3), C=round(sr(cl), 3))
        why[arm] = dict(final=fin, check=check, climb_moved=key(cl) != key(lead_r), polish_moved=key(TL) != key(cl),
                        climb_off=s2 is None, polish_moves=len(pmoves), polish_seconds=p_sec,
                        identical=key(TL) == key(N),
                        reverses_check=check != "T" and key(cl) == key(canonical(node_probe2.on_leaves(lead_tree, mr))),
                        climb=None if same_climb or s2 is None else runs[(key(lead), round(s2, 6), round(M0, 6), g)])
    rec = dict(feeder=row["feeder"], n=f.n, own=own, err_new=round(err_new, 4), err_prev=round(err_prev, 4),
               ok_a=ok_a, ok_b=ok_b, ok_c=ok_c, ok_d=ok_d, below={k: round(v, 3) for k, v in neg.items()},
               rebuilt=sorted(rivals), build_hour=h_build, rebuild_solves=rebuild_solves,
               own_climb=runs.get((key(lead_tree), round(own['switch'], 6), round(own['window'], 6), 0.)),
               check0=pick0, H=H, why=why,
               trees={k: [list(C) for C in X] for k, X in trees.items()})
    rec["meas"] = {arm: meas(row["feeder"], meters(trees[arm], f.n)) for arm in arms}
    rec["logged_key"] = list(map(list, key(T(d["tree"]))))
    rec["outcomes"] = {}
    rec["affected"] = len({key(trees[arm]) for arm in arms}) > 1      # the arms do not all end with one tree
    rec["same_as_logged"] = {arm: meters(trees[arm], f.n) == meters(T(d["tree"]), f.n) for arm in arms}
    if with_certs:              # an arm's tree other than the logged one: its outcome and the full check (the logged
        rec["logged_certs"] = dict(certified=int(sum(d["certified"])), found=int(sum(d["found"])),   # tree keeps the
                                   wrong=int(d["wrong"]))                                            # row's own)
        done = {}
        for arm in arms:
            if rec["same_as_logged"][arm]:
                continue
            kk = key(trees[arm])
            if kk not in done:
                done[kk] = certs(mr, trees[arm], f)
            rec["outcomes"][arm] = done[kk]
        # phase S (dual-path ablation): the full check of each path's tree, T_N and every arm's T_L (the logged tree
        # keeps the row's own; a tree certified once is not certified again)
        rec["path_certs"], rec["path_key"] = {}, {}
        for p in ["N", *(f"{arm}:L" for arm in arms)]:
            kk = key(trees[p])
            pk = "logged" if meters(trees[p], f.n) == meters(T(d["tree"]), f.n) else str(abs(hash(kk)))
            rec["path_key"][p] = pk
            if pk == "logged" or pk in rec["path_certs"]:
                continue
            if kk not in done:
                done[kk] = certs(mr, trees[p], f)
            rec["path_certs"][pk] = done[kk][1]
    rec["meas_path"] = {p: meas(row["feeder"], meters(trees[p], f.n)) for p in ["N", *(f"{arm}:L" for arm in arms)]}
    rec["seconds_N"] = round(float(nw.get("seconds_search", 0.))+float(nw.get("seconds_end", 0.)), 1)  # T_N's path
    rec["seconds"] = round(time.perf_counter()-t0, 1)
    return rec


def arm_rows(rows, recs, out_dir, tag, arms):
    """Each R4 arm's rows: the day with the arm's final tree and, where it differs from the logged one, its outcome."""
    from ptid.runs.node_study import write_row
    for arm in arms:
        path = Path(out_dir)/f"{arm}_{tag}.jsonl"
        path.unlink(missing_ok=True)
        for row in rows:
            rec = recs.get(row["feeder"])
            if rec is None:
                continue
            S = row["splits"]["1"]
            ok = rec["ok_a"] and rec["ok_b"] and rec["ok_c"] and rec.get("ok_d", True)
            d = dict(S["days"][0], day_end_rule=arm, day_end_ok=bool(ok))
            if arm in rec["outcomes"]:
                d = dict(d, **rec["outcomes"][arm][0], kept=rec["why"][arm]["final"] == "L")
            write_row(path, dict(row, splits={"1": dict(S, days=[d])},
                                 day_end_rule=f"{arm} on the fixed day data (leader_fixed.py --r4)"))


# ------------------------------------------------------------------ phase S (2026-12-17): dual initialisation, 2 x 2
# The user, 2026-12-17: "At the end of the probing day, construct two initial topologies" (T_N^0: the builders, the vote
# pool and the first tree MIQP on all data; T_L^0: the final probing leader after the ordinary hourly leader update)
# "Run both initial topologies through exactly the same Algorithm 1 refinement procedure ... Polish must be inside the
# main loop. Remove the independent End Climb and all additional out-of-loop day-end Polish operations." The arms (VAL0's
# search settings with the polish in the loop, VLP's loop; no end climb, no end polish, no root swap, prune or decided
# step):
#   A: T_N^0 alone, re-selection after generation only    B: T_N^0 and T_L^0, the same
#   C: T_N^0 alone, re-selection in every pass             D: T_N^0 and T_L^0, the same
# B and D keep the lower H of the two refined trees (equal H, within DUAL_TIE, keeps T_N's path). T_N^0
# (identify.first_tree) is shared by the four arms, each loop's T_N path by its two arms, and a T_L^0 equal to T_N^0
# reuses the T_N path (the same tree in, the same loop: the same tree out).
DUAL_ARMS = ("A", "B", "C", "D")
DUAL_FORM = {"A": (False, False), "B": (False, True), "C": (True, False), "D": (True, True)}    # (every pass, dual)
DUAL_TIE = 1e-9


def deletions(model, tree, gamma=.5, K=K_WIDE, eps=TOL, K3=None):
    """Every single-line deletion from `tree` (the line's meters go to its parent): ΔH = H(tree less the line) - H(tree)
    and the priced gain H(tree) - H(X) - edit_price (R4-W's wide-node refund), counted where profitable beyond eps.
    K3 (W0-W2): also the refund at every node of more than K3 children (K3 = 2: W2's rule), counted as priced3."""
    from ptid.method.sets import canonical
    from ptid.runs import node_probe2
    h = float(node_probe2.score(model, tree))
    out = []
    for L in tree:
        if 2 <= len(L) < model.leaves:
            X = canonical(C for C in tree if C != L)
            dh = float(node_probe2.score(model, X))-h
            out.append((list(L), round(dh, 3), round(-dh-edit_price(model, tree, X, gamma, K), 3),
                        None if K3 is None else round(-dh-edit_price(model, tree, X, gamma, K3), 3)))
    plain = [x for x in out if x[1] < -eps]
    priced = [x for x in out if x[2] > eps]
    extra = {} if K3 is None else dict(priced3=sum(x[3] > eps for x in out))
    return dict(lines=len(out), plain=len(plain), priced=len(priced), **extra,
                best_plain=min((x[1] for x in out), default=None), best_priced=max((x[2] for x in out), default=None),
                profitable=sorted({tuple(x[0]): x for x in plain+priced}.values(), key=lambda x: x[1]))


def refine(model, tree, st):
    """Algorithm 1's loop (identify.passes) from `tree`: the refined tree, its H, each pass (lines added, the
    re-selection's MIQP status or None when it did not run, the lines it removed, swaps, polish moves), the stop, the
    node MIQPs proved and stopped, the redundant lines removed (re-selections in passes that added no line) and the
    seconds. The pool argument of passes is only accumulated (price's selection is over the pass's own lines)."""
    from ptid.method import identify, search
    from ptid.method.sets import canonical
    from ptid.runs import node_probe2
    n0, t1 = len(search.SOLVES), time.perf_counter()
    X, _, rounds, stop = identify.passes(model, list(tree), [], st)
    X = canonical(X)
    summary = [dict(added=len(r["price"].get("added", [])),
                    reselect=(r["price"].get("re_solve") or {}).get("status"),
                    removed=r["price"].get("reselect_removed", []),
                    swaps=len((r.get("swap") or {}).get("swaps", [])), polish=r.get("polish", 0),
                    polish_gain=r.get("polish_gain"), seconds=round(r.get("search_seconds", 0.), 1),
                    log=identify.pass_log(r)) for r in rounds]          # W0-W2 (logging only)
    return dict(tree=X, H=float(node_probe2.score(model, X)), passes=summary, stop=stop,
                node=solves(search.SOLVES[n0:]), seconds=round(time.perf_counter()-t1, 1),
                redundant=sum(len(x["removed"]) for x in summary if x["added"] == 0),
                removed=sum(len(x["removed"]) for x in summary))


def cert_reuse(tree, day, load, n, whole=False):
    """Whether job_dual reuses the x5 day's logged certificates (node_probe2.outcome on the day's model and tree) for
    an arm's tree on its model (`load`: whether that model has the unmetered load, leaf n), and why. Until P0 (whole
    False, the default): when the meter groupings are the day's (meters(): leaf n dropped), so a tree that put the load
    elsewhere, or a day model without the load, reused certificates made for another tree. P0 (the orchestrator's
    decision 9; D4: "certificates recomputed where the unmetered-load placement or other structure differs"): only when
    the whole tree is the day's, every line over the model's leaves (the load's leaf included: key()), and the load
    decision is the day's (outcome() records the load's place exactly when the day's model has the load)."""
    same = meters(tree, n) == meters(T(day["tree"]), n)
    if not whole:
        return same, "meter groupings" if same else "meter groupings differ"
    if not same:
        return False, "meter groupings differ"
    if load != (day.get("load") is not None):
        return False, "load decision differs"
    if key(tree) != key(T(day["tree"])):
        return False, "unmetered-load leaf differs"
    return True, "whole tree"


def node_h(log):
    """P0 (logging only): the node MIQPs of a solve log (ptid.method.solvelog entries): proved (status 2), stopped,
    and each stopped one's gap in H (incumbent - bound, half-BIC units, the units of m)."""
    node = [x for x in log if x.get("kind") == "node"]
    stopped = [x for x in node if x.get("status") != 2]
    return dict(proved=len(node)-len(stopped), stopped=len(stopped), stopped_gaps_h=[x.get("gap") for x in stopped])


def wg_rule():
    """WG's registered Re-selection price (main_cases arm WG): node_gamma, node_price_from and K, whatever the loop."""
    from ptid.runs import main_cases as mc
    return mc.arm_settings(mc.limits("mid"))["WG"]


def wg_line(model, tree, C, wg, Hc):
    """P0 (logging only): line C against `tree` without it: the plain-H gain H(tree - C) - H(tree - C + C) when C is
    laminar with the other lines (else None and the lines it crosses), its parent's width c there and the price WG's
    Re-selection would charge it (wg.node_gamma ln(2^c - c - 2) H where wg.node_price_from says: c >= 3; else 0);
    admit: gain above the price, a one-line reading of WG's admission (the Re-selection is joint). Hc: H of a tree,
    cached."""
    from ptid.method import identify, search
    from ptid.method.sets import canonical, compatible
    C = tuple(sorted(int(i) for i in C))
    whole = canonical(tree)
    base = canonical(D for D in whole if D != C)
    out = dict(line=list(C), meters=sum(i < model.n for i in C), in_tree=C in set(whole))
    cross = [list(D) for D in base if not compatible(C, D)]
    if cross:
        return dict(out, laminar=False, crosses=cross[:4], c=None, price_h=None, gain_h=None, admit=None)
    c = identify.parent_width(model, base, C)
    priced = c >= wg.node_price_from if wg.node_price_from else c > wg.K
    price = search.node_price(model, c, wg.node_gamma)*model.N/2 if priced else 0.
    gain = Hc(base)-Hc(canonical([*base, C]))
    return dict(out, laminar=True, c=int(c), price_h=round(float(price), 4), gain_h=round(float(gain), 4),
                admit=bool(gain > price))


def origin(run, C, start):
    """P0 (logging only): how line C came into a loop's final tree (refine's record): "start" (in the loop's start
    tree, T_L^0 on the leader path), else the first stage of a pass that holds it: "generation" (line generation and
    the Re-selection), "swap", "polish" (or prune), "pair swap" (first at a pass's start: the pair swap after the
    previous pass), or "unknown"."""
    C = tuple(int(i) for i in C)
    if C in {tuple(D) for D in start}:
        return "start"
    for p in run["passes"]:
        tr = (p.get("log") or {}).get("trees") or {}
        for stage, label in (("start", "pair swap"), ("price", "generation"), ("swap", "swap"), ("polish", "polish"),
                             ("prune", "polish")):
            if C in {tuple(int(i) for i in D) for D in tr.get(stage, [])}:
                return label
    return "unknown"


def audit_terms(model, runs, trees, why, N0, L0):
    """P0 (logging only; D2's DUAL path audit, the orchestrator's decision 9, phaseW/dual_audit.py's three requests),
    with WG's Re-selection price whatever the loop (wg_rule, wg_line):
      entering    every line of T_L^0 not in T_N^0 (the leader path holds it without generating it): its gain and
                  price joining T_N^0 (at_N0) and each T_N path's final tree (at_<path>), its own gain and width in
                  T_L^0 (in_L0), and whether each path's final tree and each arm's tree hold it;
      dual_not_N  per arm, each line of its tree not in its own T_N path's final tree: how it entered (origin, on the
                  path the arm took) and its gain and price joining that T_N tree;
      rejected    per path, every line its priced Re-selection did not keep (WG, WS: priced.rejected_new) with the
                  passes, the charge at generation, its gain and price joining the tree the first rejecting pass
                  selected (at_selected: identify.pass_log's trees["price"]; a gain above 0 but below the price:
                  rejected by the price; at most 0: by H) and joining the path's final tree (at_final; later passes
                  may change its neighbourhood or cross it); whether DUAL's trees hold it;
      priced      per dual arm (B, D), each path's tree under WG's price relative to T_N^0 (H plus the price of each
                  line not in T_N^0 at its width in the tree without it) and the choice under it against the plain-H
                  choice (a reading only: D2 keeps plain H for the dual-path choice).
    One Fitter evaluation per tree (cached)."""
    from ptid.runs import node_probe2
    wg, cache = wg_rule(), {}

    def Hc(X):
        k = key(X)
        if k not in cache:
            cache[k] = float(node_probe2.score(model, X))
        return cache[k]

    tag = lambda p, e: f"{p}:{'every' if e else 'cond'}"
    sets = {tag(p, e): {tuple(C) for C in r["tree"]} for (p, e), r in runs.items()}
    in_arms = lambda C: {a: tuple(C) in {tuple(D) for D in X} for a, X in trees.items()}
    n0 = {tuple(C) for C in N0}
    entering = []
    for C in L0:
        if tuple(C) in n0:
            continue
        x = dict(at_N0=wg_line(model, N0, C, wg, Hc), in_L0=wg_line(model, L0, C, wg, Hc),
                 paths={k: tuple(C) in s for k, s in sets.items()}, arms=in_arms(C))
        for (p, e), r in runs.items():
            if p == "N":
                x[f"at_{tag(p, e)}"] = wg_line(model, r["tree"], C, wg, Hc)
        entering.append(x)
    dual_not_N = {}
    for arm, X in trees.items():
        every, _ = DUAL_FORM[arm]
        rn, p = runs[("N", every)], why[arm]["path"]
        tn = {tuple(C) for C in rn["tree"]}
        dual_not_N[arm] = [dict(origin=origin(runs[(p, every)], C, L0 if p == "L" else N0),
                                **wg_line(model, rn["tree"], C, wg, Hc)) for C in X if tuple(C) not in tn]
    rejected = {}
    for (p, e), r in runs.items():
        if p == "L" and r.get("shared"):
            continue
        got = {}
        for k, x in enumerate(r["passes"]):
            lg = x.get("log") or {}
            pr = lg.get("priced") or {}
            charged = {tuple(y["line"]): y.get("charged_h") for y in pr.get("lines", [])}
            for C in pr.get("rejected_new", []):
                g = got.setdefault(tuple(C), dict(passes=[], charged_h=charged.get(tuple(C)),
                                                  selected=(lg.get("trees") or {}).get("price")))
                g["passes"].append(k)
        rejected[tag(p, e)] = [dict(line=list(C), passes=g["passes"], charged_h=g["charged_h"],
                                    at_selected=None if g["selected"] is None else
                                    wg_line(model, T(g["selected"]), C, wg, Hc),
                                    at_final=wg_line(model, r["tree"], C, wg, Hc), arms=in_arms(C))
                               for C, g in sorted(got.items(), key=lambda kv: (len(kv[0]), kv[0]))]
    priced = {}
    for arm in trees:
        every, dual = DUAL_FORM[arm]
        if not dual:
            continue
        val = {}
        for p in ("N", "L"):
            X = runs[(p, every)]["tree"]
            val[p] = Hc(X)+sum(wg_line(model, X, C, wg, Hc)["price_h"] for C in X if tuple(C) not in n0)
        choice = "L" if val["L"] < val["N"]-DUAL_TIE else "N"
        priced[arm] = dict(N=round(val["N"], 4), L=round(val["L"], 4), choice=choice, plain=why[arm]["path"],
                           differs=choice != why[arm]["path"])
    return dict(rule=dict(node_gamma=wg.node_gamma, node_price_from=wg.node_price_from, K=wg.K),
                entering=entering, dual_not_N=dual_not_N, rejected=rejected, priced=priced)


def job_dual(row, with_certs, arms=DUAL_ARMS, loop_arm=None, whole_tree=False, audit=False, dual_limits=None):
    """The 2 x 2 on one fixed day (the row's observations and orders): T_N^0 and T_L^0 on all data, each through the
    loop with conditional and with every-pass re-selection; the arms' trees, their accuracy, certificates (full check),
    single-line deletions left, seconds and solver status; check (a): the logged T_N's H on this model as logged.
    loop_arm (W0-W2): the loops use main_cases' arm of that name (its every-pass form; the conditional form is the same
    with reselect_every off) in place of VAL0's loop; rec["loop_same_as_D"] says whether it equals D's loop.
    P0 (2026-12-18; EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0", D2 and D4; the orchestrator's
    decision 9), both off by default (the record as before): whole_tree, an arm reuses the x5 day's logged
    certificates only when its whole tree is the day's, the unmetered-load leaf and the load decision included
    (cert_reuse; until then: when its meter groupings were the day's), and otherwise is certified here (certs);
    rec["cert_source"] says which and why, and a reused tree's full false-certificate check (D4: the day's record holds
    only the restricted count) is made here (full_check, rec["cert_source"][arm]["full"]; no tree, choice or reused
    certificate changes). audit (logging only: no tree, choice or certificate changes): this job's
    solves (rec["solve_log"]: every MIQP with its step, status and gap in H, by step: the first tree, each loop, the
    certificates), the node MIQPs proved and stopped with the stopped gaps in H (rec["node_h"]), and audit_terms
    (rec["audit"]). rec["p0"] records both switches when either is on.
    dual_limits (WGT, 2026-12-19; the user: "Just use WG, but give solver more time"), off by default (the record as
    before): main_cases' arm of that name gives the searches (the first tree and every loop) its node_seconds and
    first_seconds, and nothing else; D's loop gets the same two for loop_same_as_D, so that it still compares the
    rules; rec["dual_limits"] records the arm and both limits. The certificates keep their own limit."""
    from contextlib import nullcontext
    from dataclasses import asdict, replace
    from day_replay import settings_of
    from probed_baselines import case, probed_data
    from ptid.method import identify, solvelog
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, node_probe2
    t0 = time.perf_counter()
    S = row["splits"]["1"]
    settings_of(row, own_settings(S))                    # the row's own day end (the logged tree, below)
    val0 = mc.arm_settings(mc.limits("mid"))["VAL0"]
    search_of = lambda s: {k: v for k, v in asdict(s).items() if k not in identify.END_ONLY}
    same_search = search_of(node_probe2.ST) == search_of(val0)
    vas, keep = node_probe2.ST.prev_root_swap, node_probe2.KEEP_MARGIN if node_probe2.ST.prev_margin else 0.
    st = {False: replace(val0, loop_polish=True, end_polish=False),                    # VLP's loop
          True: replace(val0, loop_polish=True, end_polish=False, reselect_every=True)}
    d_loop = st[True]
    if loop_arm:                                        # W0-W2: the arm's own loop (its node price), all else D's
        base = mc.arm_settings(mc.limits("mid"))[loop_arm]
        assert base.reselect_every and base.loop_polish and not base.end_polish, loop_arm
        st = {False: replace(base, reselect_every=False), True: base}
    lim = None
    if dual_limits:                                     # WGT: the searches' two solver limits from that arm, all else as is
        la = mc.arm_settings(mc.limits("mid"))[dual_limits]
        lim = dict(node_seconds=la.node_seconds, first_seconds=la.first_seconds)
        st = {e: replace(s, **lim) for e, s in st.items()}
        d_loop = replace(d_loop, **lim)
    d = S["days"][0]
    tg, pv, nw = d["targets"], d["end_trace"]["prev"], d["end_trace"]["new"]
    f = case(row["feeder"], S["hours"]//24, mc.pf_of(S))
    data = probed_data(f, S)
    if audit:                                           # P0 (logging only): this job's solves alone
        solvelog.LOG.clear()
        solvelog.STAGE[:] = ["other", None]
    t1 = time.perf_counter()
    i0 = len(solvelog.LOG)
    model, gate, pool, N0, first, _ = identify.first_tree(data["P"], data["Q"], data["Y"], data["V0sq"],
                                                         data["Ppcc"], data["Qpcc"], st[False])
    logs = {"first": solvelog.LOG[i0:]} if audit else None     # P0 (audit): each step's solves
    first_s = round(time.perf_counter()-t1, 1)
    N0 = canonical(N0)
    sc = lambda X: float(node_probe2.score(model, X))
    Nlog = canonical(T(nw["final"]))
    fits = max((max(C) for C in Nlog), default=-1) < model.leaves      # a tree without any line fits every model
    err_new = round(abs(sc(Nlog)-nw["H"]), 4) if fits else None
    # the row's own final (as check (a) of job_r4) on this model: its single-line deletions
    if vas:
        TLv = canonical(T(pv["after_finish"]))
    else:
        TLv = canonical(node_probe2.polish(model, canonical(node_probe2.on_leaves(T(pv["before"]), model)), model.n,
                                           node_probe2.PREV_POLISH)[0])
    logged = TLv if fits and sc(TLv) <= sc(Nlog)+keep else Nlog
    ok_a = bool(fits and err_new <= .01 and meters(logged, f.n) == meters(T(d["tree"]), f.n))
    L0 = canonical(node_probe2.on_leaves(T(tg["lead_tree"]), model))      # T_L^0: the leader after hour 24's update
    inpool = set(canonical(pool))
    runs = {}
    for every in sorted({DUAL_FORM[a][0] for a in arms}):     # the P2 study: --arms D runs the every-pass loops only
        i0 = len(solvelog.LOG)
        runs[("N", every)] = refine(model, N0, st[every])
        i1 = len(solvelog.LOG)
        runs[("L", every)] = dict(runs[("N", every)], shared=True) if key(L0) == key(N0) else \
            dict(refine(model, L0, st[every]), shared=False)
        if audit:
            logs[f"N:{'every' if every else 'cond'}"], logs[f"L:{'every' if every else 'cond'}"] = \
                solvelog.LOG[i0:i1], solvelog.LOG[i1:]
    trees, why = {}, {}
    for arm in arms:
        every, dual = DUAL_FORM[arm]
        rn, rl = runs[("N", every)], runs[("L", every)]
        p = "L" if dual and rl["H"] < rn["H"]-DUAL_TIE else "N"
        r = rl if p == "L" else rn
        trees[arm] = r["tree"]
        why[arm] = dict(path=p, H=round(r["H"], 3), H_N=round(rn["H"], 3), H_L=round(rl["H"], 3),
                        identical=key(rn["tree"]) == key(rl["tree"]),
                        seconds=round(first_s+rn["seconds"]+(rl["seconds"] if dual and not rl["shared"] else 0.), 1))
    paths = {f"{p}:{'every' if e else 'cond'}": runs[(p, e)]["tree"] for p, e in runs}
    rec = dict(feeder=row["feeder"], n=f.n, load=gate["load"], same_search=same_search, err_new=err_new, ok_a=ok_a,
               penalty=dict(kind=model.penalty, eta=model.eta, beta=model.beta, N=model.N),
               first=dict(status=first.get("status"), seconds=first_s, pool=len(inpool)),
               start=dict(identical=key(L0) == key(N0), L0_outside_pool=sum(C not in inpool for C in L0),
                          L0_lines=len(L0), N0_lines=len(N0), H_N0=round(sc(N0), 3), H_L0=round(sc(L0), 3)),
               runs={f"{p}:{'every' if e else 'cond'}": {k: v for k, v in r.items() if k != "tree"}
                     for (p, e), r in runs.items()},
               why=why, H_logged=round(sc(logged), 3), loop_arm=loop_arm, loop_same_as_D=st[True] == d_loop,
               loop_rule=dict(node_gamma=st[True].node_gamma, node_price_from=st[True].node_price_from, K=st[True].K,
                              **({"select_price": st[True].select_price} if st[True].select_price else {})),
               seconds_logged=dict(N=round(float(nw.get("seconds_search", 0.))+float(nw.get("seconds_end", 0.)), 1),
                                   prev=pv.get("seconds")),
               trees={k: [list(C) for C in X] for k, X in {**trees, **paths, "N0": N0, "L0": L0,
                                                            "logged": logged}.items()})
    rec["meas"] = {k: meas(row["feeder"], meters(X, f.n))
                   for k, X in {**trees, **paths, "N0": N0, "L0": L0, "logged": logged}.items()}
    done_del = {}
    rec["deletions"] = {}
    for k, X in {**trees, "logged": logged}.items():
        if key(X) not in done_del:
            done_del[key(X)] = deletions(model, X, K3=2)
        rec["deletions"][k] = done_del[key(X)]
    rec["outcomes"] = {}
    if with_certs:              # an arm's tree other than the logged one: its outcome and the full check
        rec["logged_certs"] = dict(certified=int(sum(d["certified"])), found=int(sum(d["found"])), wrong=int(d["wrong"]))
        done, full_done = {}, {}
        i0 = len(solvelog.LOG)
        for arm in arms:
            reuse, reason = cert_reuse(trees[arm], d, gate["load"], f.n, whole_tree)
            if whole_tree:                              # P0 (decision 9): which certificates the arm reports, and why
                rec.setdefault("cert_source", {})[arm] = dict(logged=reuse, reason=reason)
            if reuse:
                if whole_tree:                          # P0 (D4): the reused tree's full false-certificate check here
                    kk = key(trees[arm])
                    if kk not in full_done:
                        with solvelog.stage("certificate") if audit else nullcontext():
                            full_done[kk] = full_check(model, trees[arm], f)
                    rec["cert_source"][arm]["full"] = full_done[kk]
                continue
            kk = key(trees[arm])
            if kk not in done:
                with solvelog.stage("certificate") if audit else nullcontext():    # (labels the solve log only)
                    done[kk] = certs(model, trees[arm], f)
            rec["outcomes"][arm] = done[kk]
        if audit:
            logs["certificate"] = solvelog.LOG[i0:]
    if whole_tree or audit:                             # P0: the switches this record ran with
        rec["p0"] = dict(whole_tree=bool(whole_tree), audit=bool(audit))
    if lim:                                             # WGT: the searches' limits (only when given)
        rec["dual_limits"] = dict(arm=dual_limits, **lim)
    if audit:                                           # P0 (logging only)
        rec["solve_log"] = logs
        rec["node_h"] = {k: node_h(v) for k, v in logs.items()}
        rec["audit"] = audit_terms(model, runs, trees, why, N0, L0)
    rec["seconds"] = round(time.perf_counter()-t0, 1)
    return rec


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("rows", nargs="+")
    ap.add_argument("--certs", action="store_true")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--rows-out")
    ap.add_argument("--tag", default="rules")
    ap.add_argument("--r4", action="store_true", help="phase R's R4 / R5a day-end arms (job_r4) instead of the rules")
    ap.add_argument("--arms", default=",".join(R4_ARMS),
                    help="with --r4: the arms (R5a on R3's rows: B,B3,R4C; R4W: the priced end climb)")
    ap.add_argument("--only", default="", help="feeders to run (comma-separated substrings; smoke tests)")
    ap.add_argument("--sets", default="AM", help="phase S: the case sets to run, A (A and N layouts) and / or M")
    ap.add_argument("--dual", action="store_true", help="phase S: the 2 x 2 dual-initialisation arms (job_dual)")
    ap.add_argument("--loop-arm", default=None, help="W0-W2, with --dual: the loops use this main_cases arm (W0, W1, W2)")
    ap.add_argument("--whole-tree", action="store_true",
                    help="P0 (decision 9), with --dual --certs: reuse the x5 day's certificates only for an arm whose "
                         "whole tree (the unmetered-load leaf and the load decision included) is the day's, with that "
                         "tree's full false-certificate check made here")
    ap.add_argument("--audit", action="store_true",
                    help="P0 (logging only), with --dual: the solves with their gaps in H and WG's price terms")
    ap.add_argument("--dual-limits", default=None,
                    help="WGT (2026-12-19), with --dual: the searches take this main_cases arm's node_seconds and "
                         "first_seconds (WGT: 3600 s each), nothing else; default: the loop's own")
    a = ap.parse_args(argv)
    assert a.dual or not (a.whole_tree or a.audit), "--whole-tree and --audit are --dual's"
    assert a.dual or not a.dual_limits, "--dual-limits is --dual's"
    if a.dual_limits:                                   # an unknown arm fails here, before any work
        from ptid.runs import main_cases as mc
        assert a.dual_limits in mc.arm_settings(mc.limits("mid")), f"--dual-limits: unknown arm {a.dual_limits!r}"
        mc.prop_penalty((a.dual_limits,))               # PROP's line price is P2 unless PTID_PENALTY says otherwise
    assert a.certs or not a.whole_tree, "--whole-tree needs --certs (it decides which certificates DUAL reports)"
    a.arms_given = any(x == "--arms" or x.startswith("--arms=") for x in argv)   # --dual --arms D: the P2 study
    assert not a.rows_out or a.certs, "--rows-out needs --certs (a rule's own tree needs its own outcome)"
    rows = [json.loads(line) for p in a.rows for line in open(p, encoding="utf-8") if line.strip()]
    read = len(rows)
    rows = list({r["feeder"]: r for r in rows}.values())         # a feeder once (the last row)
    if len(rows) < read:                                # the 2026-12-22 review: said, no longer silent
        print(f"WARNING: {read-len(rows)} repeated rows dropped, the last row of each feeder kept", flush=True)
    from ptid.runs.main_cases import is_microgrid
    rows = [r for r in rows if ("M" if is_microgrid(r["feeder"]) else "A") in a.sets]
    if a.only:
        rows = [r for r in rows if any(s in r["feeder"] for s in a.only.split(","))]
    rows.sort(key=lambda r: -int(r["feeder"].split("_n")[1].split("_")[0]))     # longest first
    arms = tuple(a.arms.split(","))
    out = {}
    with ProcessPoolExecutor(a.workers) as pool:
        futs = [pool.submit(job_dual, r, a.certs, arms if a.arms_given else DUAL_ARMS, a.loop_arm, a.whole_tree,
                            a.audit, dual_limits=a.dual_limits) if a.dual else
                pool.submit(job_r4, r, a.certs, arms) if a.r4 else
                pool.submit(job, r, a.certs) for r in rows]
        for fut in as_completed(futs):
            rec = fut.result()
            out[rec["feeder"]] = rec
            show = ("ok_a", "err_new", "same_search", "start", "why", "seconds") if a.dual else \
                ("ok_a", "ok_b", "ok_c", "ok_d", "below", "check0", "H", "seconds") if a.r4 else \
                ("H", "final", "affected", "logged_final_ok", "seconds")
            print(rec["feeder"], {k: rec[k] for k in show}, flush=True)
    out = {r["feeder"]: out[r["feeder"]] for r in sorted(rows, key=lambda r: r["feeder"])}
    json.dump(out, open(a.out, "w"), indent=0, default=lambda x: x.item() if hasattr(x, "item") else str(x))
    if a.rows_out and not a.dual:
        (arm_rows(rows, out, a.rows_out, a.tag, arms) if a.r4 else rule_rows(rows, out, a.rows_out, a.tag))
    print("written", a.out, len(out), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
