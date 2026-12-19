"""Builds CORRESPONDENCE.md: every line of PROP's Algorithms 1 and 2 (algorithms.tex) with the code statements that
do it, each found by its exact text in the file (a statement that is missing or appears more than once is an error, so
the table cannot go stale silently).

    python correspondence.py            # writes CORRESPONDENCE.md; exit code 1 if any statement is not found once
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
A1, A2, ID, SE, MQ, MO, BU = "alg1.py", "alg2.py", "topo/method/identify.py", "topo/method/search.py", \
    "topo/method/miqp.py", "topo/method/model.py", "topo/method/builders.py"
NP2, NS, PC, POE = "topo/runs/node_probe2.py", "topo/runs/node_study.py", "topo/runs/probe_cert.py", \
    "topo/runs/probe_order_exact.py"
HH = "topo/runs/households.py"

ALG1 = [
    (1, "Gate: the unmetered power u and the 1% rule", [
        (A1, 'u = balance(P, Q, Y, V0sq, data["Ppcc"], data["Qpcc"])'), (A1, r"share = load_share(P, u)"),
        (A1, r"load = abs(share) >= st.gate"), (MO, r"def balance(P, Q, Y, V0sq, Ppcc, Qpcc):"), (MO, r"GATE = .01")]),
    (2, "Model and score H with the P2 line price (with the load: leaf n, its flow u)", [
        (A1, r"model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)"), (MO, r"class Model:"),
        (MO, r"self.beta = line_price('p2', self.N, self.p_s, lam, self.eta)"),
        (MO, r"def line_price(kind, N, p_s, lam, eta=None):"), (MO, r"def information_ratio(P, Q):"),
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
        (ID, r"tried.append(local_search(fitter, crosses, s, deadline, require))"),
        (SE, r"def local_search(fitter, crosses, start, deadline, require=()):")]),
    (6, "Tree MIQP over the pool from it (3600 s), the better kept", [
        (ID, r"r = tree_miqp(model, lines, seconds, require=require, seed=st.seed, warm=chosen, known=value,"),
        (MQ, r"def tree_miqp(model, pool, seconds, *, require=(), warm=None, cutoff=None, tighten_at=None, known=None, seed=7,")]),
    (7, "At most R = 8 passes", [(A1, r"for k in range(st.rounds):"),
                                 (ID, r"def passes(model, tree, pool, st, say=lambda *_: None):"),
                                 (ID, r"for rnd in range(st.rounds):")]),
    (8, "T_k, the pass's starting tree", [(A1, r"Tk = set(canonical(T))"),
                                          (ID, r"round_start, start_lines = set(canonical(tree)), lines_of(tree, model.leaves)")]),
    (9, "Line generation without a price: the best union that lowers H at all, over all nodes", [
        (A1, r"T, pinfo = price_select(model, T, start_lines, [], seconds, st)"),
        (ID, r"tree, pinfo = price(model, tree, start_lines, [], seconds, st)       # generation, then the selection"),
        (ID, r"return price_select(model, tree, universe, require, seconds, st)"),
        (ID, r"scan = lambda T: best_addition(model, T, st.K, st.node_seconds, wide_node_miqp=st.wide_node_miqp, node_gamma=0.,"),
        (SE, r"def best_addition(model, tree, max_children=9, node_seconds=60., chunk=200, *, wide_node_miqp=True, node_gamma=0.,"),
        (SE, r"line, _, status, bound = node_miqp(model, tree, kids, node_seconds, return_bound=True, start=start)"),
        (SE, r"def node_miqp(model, tree, kids, seconds, seed=7, *, return_bound=False, exclude=(), start=None):")]),
    (10, "Add it, at most 10 per pass, with its parent's width at generation", [
        (ID, r"while best is not None and len(added) < st.repairs:"),
        (ID, r"c_gen[key] = parent_width(model, current, key)"), (ID, r"def parent_width(model, tree, C):")]),
    (11, "The Re-selection in every pass: the new lines priced at c >= 3, kept only below H(T_k)", [
        (ID, r"priced = (lambda c: c >= st.node_price_from)"),
        (ID, r"w = lambda c: node_price(model, c, st.node_gamma) if priced(c) else 0."),
        (ID, r"extra = {C: w(width[C]) for C in added}"), (SE, r"def node_price(model, children_count, gamma):"),
        (ID, r"again, re_solve = solve(model, [*start, *generated], list(dict.fromkeys([frozenset(start), frozenset(generated)])),"),
        (ID, r"final, re_solve, removed = start, None, []"), (ID, r"if pen_again < pen_start-1e-12:")]),
    (12, "Swaps (at most 3 sweeps)", [(A1, r"T, sinfo = swaps(model, T, [], st)"), (ID, r"def swaps(model, tree, require, st):"),
                                      (ID, r'tree, record["swap"] = swaps(model, tree, [], st)'),
                                      (SE, r"def node_swap(model, tree, max_children=9, node_seconds=60., chunk=200, *, wide_node_miqp=True, keep=(),")]),
    (13, "The polish inside the loop (leaf moves gaining more than 1e-3)", [
        (A1, r"T, moves = polish(model, canonical(T), model.n)"),
        (ID, r"T, moves = polish(model, canonical(tree), model.n)"),
        (NP2, r"def polish(model, tree, n, margin=1e-3):"), (NP2, r"def move(tree, i, dest, leaves):"),
        (NP2, r"def meter_options(tree, i, leaves, cross=None):")]),
    (14, "A pass that changes nothing ends the loop (no end step follows)", [
        (A1, r"if set(canonical(T)) == Tk:"), (ID, r"if set(canonical(tree)) == round_start:"),
        (ID, 'stop = "stable: a pass left the tree unchanged"'),
        (A1, r"T = [tuple(C) for C in finish(model, [tuple(C) for C in canonical(T)], st.node_seconds, end_margin(st),"),
        (NP2, r"def finish(model, tree, seconds=SECONDS, margin=1e-3, gamma=None, root_swap=True):"),
        (NP2, r"def end_margin(st):"), (NP2, r"def off_root(on):")]),
    (15, "Certificate of every cabinet line", [
        (A1, r"certified = {str(list(L)): certify(model, T, L, n, certificate_seconds) for L in cabinet_lines(T)}"),
        (NP2, r"def certify(model, tree, line, n, seconds=SECONDS):"),
        (NS, r"def node_label(model, tree, line, seconds, seed=7, warm=True):"),
        (NP2, r"def meter_moves(model, tree, n, cross=None, which=None):")]),
    (16, "With the load: its place, decided by its moves; its evidence", [
        (A1, 'place = None if not load else dict(share=one["share"], **load_place(model, T),'),
        (NP2, r"def load_place(model, tree):"), (ID, r"def evidence(model, tree, pool, seconds, st):")]),
    (17, "Return T, the certified lines and the load's place", [
        (A1, r"return dict(tree=[list(C) for C in meter_lines(T, n)[0]], lines=[list(C) for C in canonical(T)],")]),
]
ALG2 = [
    (1, "Ask from T0 (the one-edit rivals of T0 itself, no climb: D3); leader T", [
        (A2, r"data, log, targets, lead = probe_cert.probe_day(f, sim, data, tree, first_hour, probe_cert.SECONDS, attached)"),
        (PC, r"trees = ask(model, tree, seconds, up=up, attached=attached, status=fates, climb_it=False)"),
        (PC, 'lead, log, spent, led, asks = "T", [], 0., [], 0'),
        (PC, r"def ask(model, tree, seconds=SECONDS, up=None, led=(), attached=(), status=None, climb_it=True):"),
        (PC, r'trees = {k: T for k, T in trees.items() if k == "T" or H[k]-H["T"] < target(k)}'),
        (PC, r"def built(model, tree, seconds=SECONDS, up=None):"),
        (PC, r"def questions(model, tree, seconds=SECONDS, within=M, up=None):"),
        (PC, r"def load_places(model, tree):"), (PC, r"def leaf_flows(data, model):"),
        (A2, r"tree, model, moves, _ = node_probe2.refit(data, probe_cert.SECONDS, undecided=undecided)")]),
    (2, "For each hour of the day", [(PC, r"for h in range(24):")]),
    (3, "Refit every tree on all data; the best-scored tree", [(PC, r"prev, best = lead, min(H, key=H.get)")]),
    (4, "It beats the leader by m: a new leader (LEAD_MARGIN), so it beats the working tree by m", [
        (PC, r"lead = best if H[best] < H[prev]-LEAD_MARGIN else prev"),
        (PC, 'asked = lead != "T" and H["T"]-H[lead] >= SWITCH_MARGIN'), (PC, r"LEAD_MARGIN = M")]),
    (5, "Earlier leaders stay rivals; Ask from the new leader", [
        (PC, 'led.append(trees["T"])'),
        (PC, r"trees = ask(model, trees[lead], seconds, up=up, led=led, attached=attached,")]),
    (6, "The leader is the working tree; the calibration restarts", [
        (PC, 'lead, acc, asks = "T", {}, asks+1')]),
    (7, "Calibration sums", [(PC, r"a[0], a[1] = a[0]+H[k]-H[lead]-g, a[1]+e")]),
    (8, "kappa, the realised effectiveness of the predicted evidence (posterior mean, either way)", [
        (PC, r"kappa = {k: kappa_of(*acc[k]) if k in acc else 1. for k in trees if k != lead}"),
        (PC, r"def kappa_of(realised, predicted, p0=0.):"), (PC, r"a = acc.setdefault(k, [0., 0., .5])")]),
    (9, "The gap each rival needs: its target, m (m_s for the load's place; answered rule)", [
        (PC, r"need = {k: target(k) for k in trees if k != lead}"),
        (PC, r"def target(k):")]),
    (10, "Open rivals and their shortfalls", [
        (PC, r"delta = open_questions(H, lead, need)"),
        (PC, r"return {k: need[k]-(H[k]-H[lead]) for k in need if H[k]-H[lead] < need[k]}")]),
    (11, "Order only with open rivals and budget left", [(PC, r"if delta and budget > 1e-6:")]),
    (12, "The hour's order (eq. 15) with HG-W, the half-gap weights w_R = 2 p_R, p_R = 1 / (1 + e^(g_R / 2)), over "
         "the offers the operator keeps from the participants' own menus", [
        (PC, r"felt = {lead: pred[lead], **{k: shrink(pred[lead], pred[k], kappa[k]) for k in delta}}"),
        (PC, r"def shrink(lead, rival, kappa):"), (PC, r"weight = question_weights(H, lead, delta)"),
        (PC, r"def question_weights(H, lead, delta):"), (PC, r"def p_wrong(H, lead, delta):"),
        (PC, r"return {k: 1./(1.+math.exp(min(50., (H[k]-H[lead])/2))) for k in delta}"),
        (PC, r"return {k: 2.*p for k, p in p_wrong(H, lead, delta).items()}"),
        (PC, r"offers = world.menu(h)"), (HH, r"offers = self.menu_of(up, down)"),
        (HH, r"def menu_of(up, down):"), (POE, r"def menu(case, budget):"),
        (PC, r"groups = offer_menu(case, budget)"),
        (PC, r"u, info = order(model, felt, lead, delta, fc, up, down, cap, budget, weight, offers)"),
        (PC, r"def order(model, pred, lead, delta, fc, up, down, cap, budget, weight=None, offers=None):"),
        (POE, r"def order_miqp(case, budget, seconds=20., cuts=40, start=None, rounds=12, gap=None, groups=None):"),
        (POE, r"def shortlist_exact(case, budget, K=6, groups=None):")]),
    (13, "Place the order; the hour's readings join the data", [
        (PC, r"data = join(data, sim.hours(first_hour+h, 1, dp, dq))")]),
    (14, "The day's leader on all data: the best-scored tree only if better by m", [
        (PC, r"top = min(H, key=H.get)"), (PC, r"lead = top if H[top] < H[lead]-LEAD_MARGIN else lead"),
        (PC, r"lead=lead, lead_tree=[list(C) for C in trees[lead]],")]),
    (15, "DUAL: Algorithm 1's first tree T_N^0 on all data", [
        (A2, 'end = dual(data, targets["lead_tree"])'), (A2, r"one = alg1.first_tree(data, st)"),
        (A1, r"def first_tree(data, st=None):")]),
    (16, "T_L^0, the day's leader on the model's leaves", [
        (A2, r"L0 = canonical(node_probe2.on_leaves([tuple(int(i) for i in C) for C in lead_tree], model))"),
        (NP2, r"def on_leaves(tree, model):")]),
    (17, "Algorithm 1's loop from each (one run when they are the same)", [
        (A2, r"X, passes, stop = alg1.refine(model, T0, st)"), (A2, r"rl = dict(rn) if shared else run(L0)"),
        (A1, r"def refine(model, T, st=None, say=None):")]),
    (18, "The lower H, a tie (1e-9) keeping T_N", [
        (A2, r'path = "L" if rl["H"] < rn["H"]-DUAL_TIE else "N"'), (A2, r"DUAL_TIE = 1e-9")]),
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
    errors, out = [], ["# PROP's Algorithms 1 and 2: line-by-line correspondence with the code", "",
                       "Generated by `correspondence.py` (every statement is found by its exact text; a missing or "
                       "repeated one fails the build). Line numbers of algorithms.tex count without end lines "
                       "(`algpseudocode` with `noend`). Paths are relative to this directory.", ""]
    for title, table in (("Algorithm 1", ALG1), ("Algorithm 2 (one probing day, ended by DUAL)", ALG2)):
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
    out += ["## Settings of Algorithm 1 (alg1.settings, PROP's settings; check_equivalence.py checks them against the "
            "study's arm WGT)", "",
            "| setting | value |", "| --- | --- |"]
    sys.path.insert(0, str(HERE))
    import alg1
    st = alg1.settings()
    for k in ("first_votes", "first_seconds", "rounds", "until_stable", "K", "m", "node_gamma", "node_price_from",
              "select_price", "reselect_every", "loop_polish", "end_polish", "root_swap", "end_prune", "decided_step",
              "node_seconds", "short_seconds", "long_seconds", "repairs", "swap_passes", "node_warm", "start_seconds",
              "lam"):
        out.append(f"| {k} | {getattr(st, k)} |")
    from topo.method import model as model_module, probe
    from topo.runs import node_probe2, node_study, probe_cert
    import alg2
    import run_case
    out += ["", "## Constants of both algorithms (read from topo/ and the drivers)", "",
            "| constant | value | what it is |", "| --- | --- | --- |"]
    for name, value, what in (
            ("node_study.M", node_study.M, "m, the margin of every decision (a likelihood ratio of about 100)"),
            ("node_probe2.PLACE_MARGIN", round(node_probe2.PLACE_MARGIN, 2),
             "m + ln 50: the unmetered load's place, in Algorithm 1 and in the probing day's questions"),
            ("p_s", "2 (folded, FOLDS.md)", "parameters per line, r and x, on every feeder"),
            ("model.PENALTY", "p2 (folded, FOLDS.md)", "the line price beta = 1/2 ln[N (1 + (N - 1) eta_s)]"),
            ("model.ETA_HOURS", "set by the drivers", "eta_s's hours: all (x + 0); the passive hours (a rung's start, "
                                                      "its day and DUAL)"),
            ("model.BOUND", model_module.BOUND, "upper bound of every line's r and x (pu)"),
            ("model.GATE", model_module.GATE, "the unmetered load is modelled from this share of the metered power"),
            ("probe.RB_MAX", probe.RB_MAX, "the largest r + x tan(phi) an order's predicted effect uses (pu)"),
            ("probe_cert.KAPPA_MIN", probe_cert.KAPPA_MIN, "kappa_R's floor (its ceiling is 1)"),
            ("probe_cert.AGG_SHARE", probe_cert.AGG_SHARE, "an hour's orders move at most this share of the demand"),
            ("probe_cert.CAP_VERSION", probe_cert.CAP_VERSION, "the power cap's revision: 2, from the passive days' "
                                                               "demand only"),
            ("probe_cert.ORDER_SECONDS", probe_cert.ORDER_SECONDS, "the hour's order MIQP's limit (s)"),
            ("probe_cert.LEAD_MARGIN", probe_cert.LEAD_MARGIN, "the hourly leader changes only by this much"),
            ("alg2.DUAL_TIE", alg2.DUAL_TIE, "DUAL takes T_L only when its H is lower by more than this"),
            ("run_case.PASSIVE", run_case.PASSIVE, "the rung's passive days by default (5 + 1; --passive)")):
        out.append(f"| {name} | {value} | {what} |")
    (HERE/"CORRESPONDENCE.md").write_text("\n".join(out)+"\n", encoding="utf-8")
    if errors:
        print("\n".join(errors))
        sys.exit(1)
    print("CORRESPONDENCE.md written; every statement found exactly once")


if __name__ == "__main__":
    main()
