"""Builds CORRESPONDENCE.md: every line of Algorithms 1 and 2 (algorithms.tex) with the code statements that do it,
each found by its exact text in the file (a statement that is missing or appears more than once is an error, so the
table cannot go stale silently).

    python correspondence.py            # writes CORRESPONDENCE.md; exit code 1 if any statement is not found once
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
A1, ID, SE, MQ, MO, BU = "alg1.py", "topo/method/identify.py", "topo/method/search.py", "topo/method/miqp.py", \
    "topo/method/model.py", "topo/method/builders.py"
NP2, MC, NS, NL, PC, POE = "topo/runs/node_probe2.py", "topo/runs/main_cases.py", "topo/runs/node_study.py", \
    "topo/runs/node_ladder.py", "topo/runs/probe_cert.py", "topo/runs/probe_order_exact.py"

ALG1 = [
    (1, "Gate: the unmetered power u and the 1% rule", [
        (A1, 'u = balance(P, Q, Y, V0sq, data["Ppcc"], data["Qpcc"])'), (A1, r"share = load_share(P, u)"), (A1, r"load = abs(share) >= st.gate"),
        (MO, r"def balance(P, Q, Y, V0sq, Ppcc, Qpcc):"), (MO, r"GATE = .01")]),
    (2, "Model and score H (with the load: leaf n, its flow u)", [(A1, r"model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)"), (MO, r"class Model:"),
                              (MO, r"    def crit(self, family):")]),
    (3, "Nine builders' trees and votes", [(A1, r"trees = builder_trees(P, Q, Y, V0sq, u)"),
                                           (A1, r"votes = Counter(C for t in trees for C in set(canonical(t)))"),
                                           (BU, r"def builder_trees(")]),
    (4, "Pool: lines with at least 3 votes; with the load, each with and without it", [
        (A1, r"pool = canonical(C for C in canonical(C for t in trees for C in t) if votes[C] >= st.first_votes)"),
        (A1, r"pool, starts = with_load(pool, n), [frozenset(place_load(model, t)[0]) for t in trees]"),
        (ID, r"def with_load(groupings, n):"), (ID, r"def place_load(model, meter_tree):"),
        (ID, r"groupings = canonical(C for C in groupings if votes[C] >= st.first_votes)")]),
    (5, "Local search from the empty tree and each builder tree", [
        (A1, r"T, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)"),
        (ID, r"tried = [local_search(fitter, crosses, s, time.perf_counter()+per, require)"),
        (SE, r"def local_search(fitter, crosses, start, deadline, require=()):")]),
    (6, "Tree MIQP over the pool from it (900 s), the better kept", [
        (ID, r"r = tree_miqp(model, lines, seconds, require=require, seed=st.seed, warm=chosen, known=value,"),
        (MQ, r"def tree_miqp(model, pool, seconds, *, require=(), warm=None, cutoff=None, tighten_at=None, known=None, seed=7,")]),
    (7, "At most R = 8 passes", [(A1, r"for k in range(st.rounds):"), (ID, r"def passes(model, tree, pool, st, say=lambda *_: None):"), (ID, r"for rnd in range(st.rounds):")]),
    (8, "T_k, the pass's starting tree", [(A1, r"Tk = set(canonical(T))"), (ID, r"round_start, start_lines = set(canonical(tree)), lines_of(tree, model.leaves)")]),
    (9, "Line generation: the best paying union over all nodes", [
        (ID, r"def price(model, tree, universe, require, seconds, st):"),
        (SE, r"def best_addition(model, tree, max_children=9, node_seconds=60., chunk=200, *, wide_node_miqp=True, node_gamma=0.,"),
        (SE, r"extra = node_price(model, len(kids), node_gamma) if len(kids) > max_children else 0."),
        (SE, r"line, _, status, bound = node_miqp(model, tree, kids, node_seconds, return_bound=True, start=start)"),
        (SE, r"def node_miqp(model, tree, kids, seconds, seed=7, *, return_bound=False, exclude=(), start=None):")]),
    (10, "Add it, at most 10 per pass", [(ID, r"while best is not None and len(added) < st.repairs:")]),
    (11, "Selection: Solve over T_k and the added lines", [
        (A1, r"T, pinfo = price(model, T, start_lines, [], seconds, st)"),
        (ID, r"again, re_solve = solve(model, [*universe, *tree], [frozenset(tree)], seconds, st, require)"),
        (ID, r"tree, pinfo = price(model, tree, start_lines, [], seconds, st)       # generation, then the selection")]),
    (12, "Swaps (at most 3 sweeps)", [(A1, r"T, sinfo = swaps(model, T, [], st)"), (ID, r"def swaps(model, tree, require, st):"),
                                      (ID, r'tree, record["swap"] = swaps(model, tree, [], st)'),
                                      (SE, r"def node_swap(model, tree, max_children=9, node_seconds=60., chunk=200, *, wide_node_miqp=True, keep=(),")]),
    (13, "A pass that changes nothing ends the loop", [
        (A1, r"if set(canonical(T)) == Tk:"), (ID, r"if set(canonical(tree)) == round_start:"),
        (ID, 'stop = "stable: a pass left the tree unchanged"')]),
    (14, "Root swap, then polish", [(A1, r"T = [tuple(C) for C in finish(model, [tuple(C) for C in canonical(T)], st.node_seconds)[0]]"),
                                    (NP2, r"def finish(model, tree, seconds=SECONDS, margin=1e-3):"),
                                    (NL, r"def question(tree):"), (NL, r"def final_tree(model, flat, scan, replaces, K=9):"),
                                    (NP2, r"if score(model, swapped) >= score(model, tree):"),
                                    (NP2, r"def polish(model, tree, n, margin=1e-3):"), (NP2, r"def move(tree, i, dest, leaves):"),
                                    (NP2, r"def meter_options(tree, i, leaves, cross=None):")]),
    (15, "Prune", [(A1, r"T = [tuple(C) for C in prune(model, T)[0]]"), (MC, r"def prune(model, tree, gamma=.5, K=9):")]),
    (16, "The decided tree at m; the lines it drops are the undecided lines U", [
        (A1, r"T, undecided = decided(model, T)"), (NP2, r"def decided(model, tree, margin=M):")]),
    (17, "Certificate of every cabinet line", [
        (A1, r"certified = {str(list(L)): certify(model, T, L, n, certificate_seconds) for L in cabinet_lines(T)}"),
        (NP2, r"def certify(model, tree, line, n, seconds=SECONDS):"), (NS, r"def node_label(model, tree, line, seconds, seed=7, warm=True):"),
        (NP2, r"def meter_moves(model, tree, n, cross=None, which=None):")]),
    (18, "With the load: its place, decided by its moves; its evidence", [
        (A1, r"place = None if not load else dict(share=share, **load_place(model, T),"),
        (NP2, r"def load_place(model, tree):"), (ID, r"def evidence(model, tree, pool, seconds, st):")]),
    (19, "Return T, the certified lines, the undecided lines and the load's place", [
        (A1, r"return dict(tree=[list(C) for C in meter_lines(T, n)[0]], lines=[list(C) for C in canonical(T)],"),
        (A1, r"undecided=[dict(line=list(C), rise=round(r, 2)) for C, r in undecided],")]),
]
ALG2 = [
    (1, "Ask from T0 (climb and one-edit rivals; T + L for each undecided line L of U0); leader T", [
        (PC, r"trees, meters, rate = ask(model, tree, data, first_hour, 24, seconds, up=up, attached=attached)"),
        (PC, 'lead, log, spent, led, asks = "T", [], 0., [], 0'),
        (PC, r"def ask(model, tree, data, first_hour, hours_left, seconds=SECONDS, up=None, led=(), attached=()):"),
        (PC, r'trees[f"undecided {j}"] = T'),
        (PC, r"tree, model, moves, _ = node_probe2.refit(data, seconds, undecided=undecided)"),
        (PC, r"attached, undecided = [C for C, _ in undecided], []"),
        (PC, r"def climb(model, tree, seconds=SECONDS, up=None):"), (PC, r"def questions(model, tree, seconds=SECONDS, within=M, up=None):"),
        (PC, r"def load_places(model, tree):"), (PC, r"def leaf_flows(data, model):")]),
    (2, "For each hour of the day", [(PC, r"for h in range(24):")]),
    (3, "Refit every tree on all data; the best-scored tree", [(PC, r"prev, best = lead, min(H, key=H.get)")]),
    (4, "It beats the leader by m: a new leader (LEAD_MARGIN), so it beats the working tree by m", [
        (PC, r"lead = best if H[best] < H[prev]-LEAD_MARGIN else prev"), (PC, 'asked = lead != "T" and H["T"]-H[lead] >= M'),
        (PC, r"LEAD_MARGIN = M")]),
    (5, "Earlier leaders stay rivals; Ask from the new leader", [
        (PC, 'led.append(trees["T"])'), (PC, r"trees, _, rate = ask(model, trees[lead], data, first_hour, 24-h, seconds, up=up, led=led,")]),
    (6, "The leader is the working tree; the calibration restarts", [
        (PC, 'lead, rates, orates, acc, asks = "T", {"T": rate}, {}, {}, asks+1')]),
    (7, "Calibration sums", [(PC, r"a[0], a[1] = a[0]+H[k]-H[lead]-g, a[1]+e")]),
    (8, "kappa, the realised share (posterior mean, either way)", [
        (PC, r"kappa = {k: kappa_of(*acc[k]) if k in acc else 1. for k in trees if k != lead}"),
        (PC, r"def kappa_of(realised, predicted, p0=0.):"), (PC, r"a = acc.setdefault(k, [0., 0., .5])")]),
    (9, "The gap each rival needs (answered rule)", [(PC, r"need = {k: margin(kappa[k]*rates[lead][k], 24-h, target(k)) for k in trees if k != lead}"),
                                                     (PC, r"def margin(rate, hours_left, aim=M):")]),
    (10, "Open rivals and their shortfalls", [(PC, r"delta = {k: need[k]-(H[k]-H[lead]) for k in need if H[k]-H[lead] < need[k]}")]),
    (11, "Order only with open rivals and budget left", [(PC, r"if delta and budget > 1e-6:")]),
    (12, "The hour's order (eq. 15) with the weights w_R = 2 p_R (phi_R - pi_R) m / (n delta_R)", [
        (PC, r"weight = question_weights(trees, lead, H, delta, model.n, felt_rate, 24-h, reach)"),
        (PC, r"def question_weights(trees, lead, H, delta, n, rate=None, hours=24, reach=None):"),
        (PC, r"def odds(H, lead, delta, rate=None, hours=24):"), (PC, r"def settled_by_end(gap, rate, hours, aim=M):"),
        (PC, r"def probing_settles(H, lead, delta, reach=None, hours=24):"),
        (PC, r"reach = {k: kappa[k]*have[k] for k in delta}"),
        (PC, r"def order_rate(model, trees, lead, k, delta, data, first_hour, up, down, cap, budget):"),
        (PC, r"u, info = order(model, felt, lead, delta, fc, up, down, cap, budget, weight)"),
        (PC, r"def order(model, pred, lead, delta, fc, up, down, cap, budget, weight=None):"),
        (POE, r"def order_miqp(case, budget, seconds=20., cuts=40, start=None, rounds=12, gap=None):"),
        (POE, r"def shortlist_exact(case, budget, K=6):")]),
    (13, "Place the order; the hour's readings join the data", [
        (PC, r"data = join(data, sim.hours(first_hour+h, 1, u, None if u is None else ORDER_TAN*u))")]),
    (14, "The day's leader on all data: the best-scored tree only if better by m", [
        (PC, r"top = min(H, key=H.get)"), (PC, r"lead = top if H[top] < H[lead]-LEAD_MARGIN else lead")]),
    (15, "End climb", [(PC, 'climbed = climb(model, lead, seconds, node_probe.participants(f)[0])[0]["T"]')]),
    (16, "Algorithm 1 on all data; the climbed leader finished; each with its undecided lines", [
        (PC, r"tree, model, moves, kept = node_probe2.refit(data, seconds, prev=lead, undecided=undecided)"),
        (NP2, r"tree, dropped = decided(model, tree)"), (NP2, r"old, old_dropped = decided(model, old)"),
        (NP2, 'out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], ST)'),
        (NP2, r'start = out["lines"] if out["gate"]["load"] else out["tree"]'),
        (NP2, r"old, old_moves = finish(model, on_leaves(prev, model), ST.node_seconds, PREV_POLISH)")]),
    (17, "Keep the climbed leader unless Algorithm 1 is better by m; the kept tree's undecided lines go on", [
        (NP2, r"if score(model, old) <= score(model, tree)+KEEP_MARGIN:"), (NP2, r"undecided.extend(old_dropped)"),
        (NP2, r"undecided.extend(dropped)")]),
]


def locate(path, text):
    lines = (HERE/path).read_text(encoding="utf-8").splitlines()
    if text.startswith("^"):
        pat = re.compile(text)
        hits = [i+1 for i, l in enumerate(lines) if pat.search(l)]
    else:
        hits = [i+1 for i, l in enumerate(lines) if text in l]
    return hits


def main():
    errors, out = [], ["# Algorithms 1 and 2: line-by-line correspondence with the code", "",
                       "Generated by `correspondence.py` (every statement is found by its exact text; a missing or "
                       "repeated one fails the build). Line numbers of algorithms.tex count without end lines "
                       "(`algpseudocode` with `noend`). Paths are relative to this directory.", ""]
    for title, table in (("Algorithm 1", ALG1), ("Algorithm 2 (one probing day)", ALG2)):
        out += [f"## {title}", "", "| line | step | code |", "| ---: | --- | --- |"]
        for line, step, refs in table:
            cells = []
            for path, text in refs:
                hits = locate(path, text)
                if len(hits) != 1:
                    errors.append(f"{title} line {line}: {path}: {text!r} found {len(hits)} times")
                    continue
                shown = text.lstrip("^").rstrip("$").replace("\\(", "(").replace("\\)", ")").replace("\\", "")
                cells.append(f"[{path}:{hits[0]}]({path}#L{hits[0]}) `{shown.strip()[:90]}`")
            out.append(f"| {line} | {step} | " + "<br>".join(cells) + " |")
        out.append("")
    out += ["## Settings of Algorithm 1 (alg1.settings, the proposed settings; check_equivalence.py checks them against "
            "the study's)", "",
            "| setting | value |", "| --- | --- |"]
    sys.path.insert(0, str(HERE))
    import alg1
    st = alg1.settings()
    for k in ("first_votes", "first_seconds", "rounds", "until_stable", "K", "m", "node_gamma", "node_seconds",
              "short_seconds", "long_seconds", "repairs", "swap_passes", "node_warm", "start_seconds", "lam"):
        out.append(f"| {k} | {getattr(st, k)} |")
    from topo.method import model as model_module, probe
    from topo.runs import node_probe2, node_study, probe_cert
    import run_case
    out += ["", "## Constants of both algorithms (read from topo/ and the drivers)", "",
            "| constant | value | what it is |", "| --- | --- | --- |"]
    for name, value, what in (
            ("node_study.M", node_study.M, "m, the margin of every decision (a likelihood ratio of about 100)"),
            ("node_probe2.PLACE_MARGIN", round(node_probe2.PLACE_MARGIN, 2),
             "m + ln 50: the unmetered load's place, in Algorithm 1 and in the probing day's questions"),
            ("p_s", "2 (folded, FOLDS.md)", "parameters priced per line, r and x, on every feeder"),
            ("model.BOUND", model_module.BOUND, "upper bound of every line's r and x (pu)"),
            ("model.GATE", model_module.GATE, "the unmetered load is modelled from this share of the metered power"),
            ("probe.RB_MAX", probe.RB_MAX, "the largest r + x tan(phi) an order's predicted effect uses (pu)"),
            ("probe_cert.Z_DAY", probe_cert.Z_DAY, "dropped: a question is answered at its margin"),
            ("probe_cert.KAPPA_MIN", probe_cert.KAPPA_MIN, "kappa_R's floor (its ceiling is 1)"),
            ("probe_cert.AGG_SHARE", probe_cert.AGG_SHARE, "an hour's orders move at most this share of the demand"),
            ("probe_cert.ORDER_SECONDS", probe_cert.ORDER_SECONDS, "the hour's order MIQP's limit (s)"),
            ("probe_cert.CLIMB", probe_cert.CLIMB, "the climb's moves to a better rival, at most"),
            ("run_case.PASSIVE", run_case.PASSIVE, "the rung's passive days by default (5 + 1; --passive)")):
        out.append(f"| {name} | {value} | {what} |")
    (HERE/"CORRESPONDENCE.md").write_text("\n".join(out)+"\n", encoding="utf-8")
    if errors:
        print("\n".join(errors))
        sys.exit(1)
    print("CORRESPONDENCE.md written; every statement found exactly once")


if __name__ == "__main__":
    main()
