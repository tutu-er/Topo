"""The width price from what noise can gain (PLAN_WP.md), replayed on the stored runs of PROP.

  replay OUT.jsonl I/N rf ROWS.jsonl          the 56 real-feeder runs of RF2 (part I of N)
  replay OUT.jsonl I/N syn ROWS.jsonl         the 96 synthetic cases (arms WGT = PROP and W0T = PROP without the width price)
  go OUT.jsonl I/N SECONDS RULES REPLAY.jsonl ...   (after replay) the runs whose selection is new under RULES (NOISE,NOISE99 or NONE) go on with
                                              Algorithm 1's own code; NOW goes on from the same pass beside NOISE and NOISE99
  test                                        one real run goes on with PROP's price and must end at PROP's tree

Only the Re-selection knows the width price, so the lines that a pass generates depend on its first tree alone. A rule's run is therefore a path through the
stored passes as long as every selection was stored; `replay` follows it and says where it leaves them."""

from __future__ import annotations

import json
import sys
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

import rf_cases as C
import rf_model as M
import rf4_oracle as O
import wp_noise as W

RULES = ("NOW", "NOISE", "NOISE99", "NONE")
tup = lambda L: [tuple(c) for c in L]


def settings(seconds=None):
    from ptid.runs import main_cases as mc
    st = mc.arm_settings(mc.limits("mid"))["WGT"]
    assert st.select_price == "gen" and st.node_price_from == 3 and st.node_gamma == .5 and st.reselect_every and st.loop_polish and st.node_swap and not st.pair_swap and not st.node_pairs and not st.loop_prune
    return st if seconds is None else replace(st, node_seconds=float(seconds))


class Prices:
    """w of a new line, in H, for every rule: from the node that generated it."""

    def __init__(self, m):
        self.m, self.memo = m, {}

    def node(self, tree, line):
        from ptid.method.search import node_price
        from ptid.method.sets import basis, canonical, children
        m = self.m
        key = (frozenset(tree), None)
        if key not in self.memo:
            self.memo[key] = children(canonical([*tree, *basis(m.leaves)]), m.leaves)
        ch = self.memo[key]
        v = min((v for v in ch if set(line) < set(v)), key=len)
        if (key[0], v) not in self.memo:
            kids, t0 = ch[v], time.time()
            g = W.largest(m, tree, kids)
            q95, q99 = np.quantile(g, .95), np.quantile(g, .99)
            now = node_price(m, len(kids), .5)*m.N/2 if len(kids) >= 3 else 0.
            self.memo[key[0], v] = dict(c=len(kids), mean=float(g.mean()), q95=float(q95), q99=float(q99), beta=m.beta, NOW=now, NOISE=max(0., float(q95)-m.beta), NOISE99=max(0., float(q99)-m.beta), NONE=0.,
                                        seconds=round(time.time()-t0, 1))
        s = set(line)
        return dict(self.memo[key[0], v], inside=sum(set(k) <= s for k in ch[v]))

    def lines(self, tree, added):
        """[(line, its prices)] in the order of the generation; the tree grows line by line."""
        from ptid.method.sets import lines_of
        out, cur = [], tuple(tree)
        for c in added:
            out.append((c, self.node(cur, c)))
            cur = lines_of([*cur, c], self.m.leaves)
        return out


def select(m, start, priced, rule, st):
    """price_select's Re-selection with a rule's prices."""
    from ptid.method import identify as I
    from ptid.method.model import Fitter
    from ptid.method.sets import lines_of
    start = lines_of(start, m.leaves)
    full = lines_of([*start, *(c for c, _ in priced)], m.leaves)
    extra = {c: p[rule]/(m.N/2) for c, p in priced}
    S, info = I.solve(m, [*start, *full], list(dict.fromkeys([frozenset(start), frozenset(full)])), 60., st, [], extra=extra)
    S = lines_of(S, m.leaves)
    fit = Fitter(m, [*start, *full, *S], extra)
    return (S if fit.crit(S) < fit.crit(start)-1e-12 else start), info


def score(m, f, tree):
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    truth, n = canonical(f.truth()[0]), f.n
    T = canonical([t for t in tree if 2 <= len(t) < n])
    H = lambda t: O.exact(m, t)+m.beta*len(t)
    hit = len(set(T) & set(truth))
    return dict(kept=O.mast(T, truth, n), n=n, right=int(mc.right_paths(T, f)[0]), true=len(truth), found=hit, lines=len(T), false=len(T)-hit, H=H(T)-H(truth))


def case_rf(r):
    f, _, m = M.of_row(r)
    return r["key"], f, m, {"WGT": r["arms"]["WGT"]}


def case_syn(r):
    from ptid.method import model as MM
    from ptid.method.sets import canonical
    from ptid.runs.node_study import Simulator
    from wrong_cert_check import feeder, name_of
    f = feeder(r, 8)
    data = Simulator(f).history()
    assert not r["load_modelled"]
    unit = M._unit(data)
    L = r["arms"]["WGT"]["passes"][-1]["log"]
    s = M.stored_sigma2(unit, canonical(tup(L["trees"]["polish"])), L["H"]["polish"])
    old, MM.saturated_sigma2 = MM.saturated_sigma2, lambda *a: s
    try:
        m = MM.Model(data["P"], data["Q"], data["Y"], data["V0sq"])
    finally:
        MM.saturated_sigma2 = old
    q, first = r["penalty"], r["arms"]["WGT"]["passes"][0]["log"]
    T = canonical(tup(first["trees"]["start"]))
    assert abs(m.beta-q["beta"]) < 1e-9 and m.N == q["N"] and abs(O.exact(m, T)+m.beta*len(T)-first["H"]["start"]) < 1e-3*max(1., first["H"]["start"]/1e4), (name_of(r), "not the run's data")
    return f"{name_of(r)}|{f.hours//24}", f, m, {a: r["arms"][a] for a in ("WGT", "W0T")}


def stored(arms):
    """{first tree of a pass: [(arm, pass, lines added, tree selected, tree at the end)]}"""
    out = {}
    for a, x in arms.items():
        for k, p in enumerate(x["passes"]):
            t = p["log"]["trees"]
            out.setdefault(frozenset(tup(t["start"])), []).append((a, k, tup(p["log"]["added"]), frozenset(tup(t["price"])), frozenset(tup(t["polish"]))))
    return out


def follow(m, arms, rule, P, st):
    S = stored(arms)
    T, steps = frozenset(tup(arms["WGT"]["passes"][0]["log"]["trees"]["start"])), []
    for k in range(st.rounds):
        here = S.get(T)
        if not here:
            return dict(end="no stored pass", at=k, start=sorted(T), steps=steps)
        priced = P.lines(sorted(T), here[0][2])
        sel, info = select(m, sorted(T), priced, rule, st)
        sel = frozenset(sel)
        steps.append(dict(arm=here[0][0], status=info["status"], lines=[dict(size=len(c), taken=c in sel, stored=c in here[0][3], **{q: p[q] for q in ("c", "inside", "q95", "NOW", "NOISE", "NOISE99")}) for c, p in priced]))
        same = [h for h in here if h[3] == sel]
        if not same:
            return dict(end="new", at=k, start=sorted(T), selected=sorted(sel), steps=steps)
        nxt = same[0][4]
        steps[-1]["to"] = same[0][0]
        if nxt == T:
            return dict(end="stored", at=k, tree=sorted(nxt), steps=steps)
        T = nxt
    return dict(end="stored", at=k, tree=sorted(T), steps=steps)


def cases(kind, path, part):
    i, n = map(int, part.split("/"))
    R = [json.loads(x) for x in open(path, encoding="utf-8")]
    if kind == "rf":
        R = [r for r in R if r["arm"] == "PROP" and r["ohm"] == .5 and r["layout"] in C.FEEDERS]
    R.sort(key=lambda r: json.dumps(r["feeder"], sort_keys=True))
    return [r for j, r in enumerate(R) if j % n == i]


def replay(out, part, kind, path):
    st, make = settings(), dict(rf=case_rf, syn=case_syn)[kind]
    done = {json.loads(x)["key"] for p in Path(out).parent.glob("wp_[rs]*.jsonl") for x in open(p)}                          # finished in any part
    for r in cases(kind, path, part):
        t0 = time.time()
        if (r["key"] if kind == "rf" else f"{r['feeder']['name']}|{r['feeder']['hours']//24}") in done:
            continue
        key, f, m, arms = make(r)
        P = Prices(m)
        q = dict(key=key, kind=kind, n=f.n, beta=m.beta, rules={}, prop=score(m, f, tup(arms["WGT"]["tree"])))
        for rule in RULES:
            a = follow(m, arms, rule, P, st)
            if "tree" in a:
                a["score"] = score(m, f, a["tree"])
            q["rules"][rule] = a
        q["nodes"] = [v for k, v in P.memo.items() if k[1] is not None]
        with open(out, "a", encoding="utf-8", newline="\n") as fh:
            fh.write(json.dumps(q)+"\n")
        final = {tuple(sorted(c)) for c in tup(arms["WGT"]["tree"])}
        ok = q["rules"]["NOW"]["end"] == "stored" and {tuple(c) for c in q["rules"]["NOW"]["tree"]} == final
        print(f"{key}: NOW {'= PROP' if ok else 'NOT PROP'}, kept {q['prop']['kept']}/{f.n}; "+"; ".join(f"{x} {q['rules'][x]['end']}" + (f" {q['rules'][x]['score']['kept']}" if "score" in q["rules"][x] else f" at pass {q['rules'][x]['at']}")
              for x in RULES[1:])+f"; {len(q['nodes'])} nodes, {time.time()-t0:.0f} s", flush=True)


# ------------------------------------------------------------------ the runs that leave the stored paths
def finish(m, start, sel, rule, P, st, at):
    """Algorithm 1 from a new selection on: swaps and polish of this pass, then whole passes (ptid.method.identify.passes with the rule's prices)."""
    from ptid.method import identify as I, search as SE
    from ptid.method.sets import canonical, lines_of
    from ptid.runs.node_probe2 import polish
    first, T, log = len(SE.SOLVES), frozenset(start), []

    def ends(tree):
        tree = I.swaps(m, lines_of(tree, m.leaves), [], st)[0]
        return frozenset(lines_of(polish(m, canonical(tree), m.n)[0], m.leaves))
    new, k = ends(sel), at
    while new != T and k+1 < st.rounds:
        k, T = k+1, new
        cur, added = lines_of(sorted(T), m.leaves), []
        while len(added) < st.repairs:
            best, _ = SE.best_addition(m, cur, st.K, st.node_seconds, wide_node_miqp=st.wide_node_miqp, node_gamma=0., wide_greedy=st.wide_node_greedy, node_warm=st.node_warm, node_pairs=False, price_from=st.node_price_from)
            if best is None:
                break
            added.append(lines_of([best], m.leaves)[0])
            cur = lines_of([*cur, best], m.leaves)
        priced = P.lines(sorted(T), added)
        sel = select(m, sorted(T), priced, rule, st)[0]
        log.append([dict(size=len(c), taken=c in set(sel), **{q: p[q] for q in ("c", "NOW", "NOISE")}) for c, p in priced])
        new = ends(sel)
    s = SE.SOLVES[first:]
    return sorted(new), dict(passes=k+1, stable=new == T, solves=len(s), stopped=sum(x[2] != 2 for x in s), widest=max((x[0] for x in s), default=0), log=log)


def go(out, part, seconds, rules, files):
    st = settings(seconds)
    i, n = map(int, part.split("/"))
    todo = []
    for p in files:
        for x in open(p, encoding="utf-8"):
            q = json.loads(x)
            new = {}
            for rule in rules.split(","):
                a = q["rules"][rule]
                if a["end"] == "new":
                    new.setdefault((a["at"], json.dumps(a["start"])), []).append(rule)
            if new:
                todo.append((q, new))
    todo.sort(key=lambda t: t[0]["key"])
    todo = [t for j, t in enumerate(todo) if j % n == i]
    done = {(r["key"], r["rule"], r["at"]) for r in map(json.loads, open(out))} if Path(out).exists() else set()
    R = {}
    for q, _ in todo:
        R[q["key"]] = None
    for path, make in ((ROWS["rf"], case_rf), *((p, case_syn) for p in ROWS["syn"])):
        for x in open(path, encoding="utf-8"):
            r = json.loads(x)
            if make is case_rf:
                key = r["key"]
            else:
                key = f"{r['feeder']['name']}|{r['feeder']['hours']//24}"
            if key in R and (make is case_syn or r["arm"] == "PROP"):
                R[key] = (r, make)
    for q, new in todo:
        r, make = R[q["key"]]
        key, f, m, arms = make(r)
        P = Prices(m)
        for (at, _), rules in new.items():
            for rule in rules if rules == ["NONE"] else [*rules, "NOW"]:
                if (key, rule, at) in done:
                    continue
                t0 = time.time()
                a = q["rules"][rule]
                if rule == "NOW":                                                   # PROP's own selection at the same pass, with the short limit
                    here = stored(arms)[frozenset(tup(q["rules"][rules[0]]["start"]))][0]
                    start, sel = q["rules"][rules[0]]["start"], sorted(select(m, sorted(tup(q["rules"][rules[0]]["start"])), P.lines(sorted(tup(q["rules"][rules[0]]["start"])), here[2]), "NOW", st)[0])
                else:
                    start, sel = a["start"], a["selected"]
                tree, info = finish(m, tup(start), tup(sel), rule, P, st, at)
                rec = dict(key=key, kind=q["kind"], rule=rule, at=at, tree=tree, info=info, score=score(m, f, tree), prop=q["prop"], seconds=round(time.time()-t0))
                with open(out, "a", encoding="utf-8", newline="\n") as fh:
                    fh.write(json.dumps(rec)+"\n")
                print(f"{key} {rule} from pass {at}: kept {rec['score']['kept']}/{f.n} (PROP {q['prop']['kept']}), H {rec['score']['H']-q['prop']['H']:+.2f} against PROP's tree; lines {rec['score']['lines']} ({rec['score']['false']} false; "
                      f"PROP {q['prop']['false']}); {info['passes']} passes{'' if info['stable'] else ', not stable'}, {info['stopped']} of {info['solves']} node problems stopped; {rec['seconds']} s", flush=True)


BASE = "C:/0-workspace/Topo/runs_mirror/"
ROWS = dict(rf=BASE+"RFX/rf2_rows.jsonl", syn=(BASE+"E2P/d8_E2P_s8186.jsonl", BASE+"E2P/d6_E2P_s8186.jsonl"))


def test(seconds=20):
    R = {r["key"]: r for r in map(json.loads, open(ROWS["rf"], encoding="utf-8"))}
    for key in ("F83|0|8|PROP|0.5",):
        _, f, m, arms = case_rf(R[key])
        st, P = settings(seconds), Prices(m)
        T = tup(arms["WGT"]["passes"][0]["log"]["trees"]["start"])
        priced = P.lines(sorted(T), tup(arms["WGT"]["passes"][0]["log"]["added"]))
        for (c, p), q in zip(priced, arms["WGT"]["passes"][0]["log"]["priced"]["lines"]):
            assert p["c"] == q["c_gen"] and abs(p["NOW"]-q["w_gen_h"]) < 1e-3
            print(len(c), {k: round(v, 2) for k, v in p.items()})
        sel = select(m, T, priced, "NOW", st)[0]
        assert set(sel) == set(tup(arms["WGT"]["passes"][0]["log"]["trees"]["price"])), "the selection differs"
        t0 = time.time()
        tree, info = finish(m, T, sel, "NOW", P, st, 0)
        print(key, set(tree) == set(tup(arms["WGT"]["tree"])), {k: v for k, v in info.items() if k != "log"}, f"{time.time()-t0:.0f} s")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "replay":
        replay(*a[1:])
    elif a[0] == "go":
        go(a[1], a[2], float(a[3]), a[4], a[5:])
    else:
        test()
