"""The earlier Algorithm 1 (draft v17), which arms B, L, D, N and P of main_cases run: after the first tree, flip-test
labels and anchors (the decided groupings: labels.py, anchors.py), the tree MIQP over the anchored universe with every
anchor required, pricing and a re-solve, until the stopping rule (Lemma 3) holds or `rounds` searches were made; also
the first solve's vote price (arm P) and a first solve shared by paired arms (paired_first).

Split out of identify.py on 2026-12-02: identify.identify hands every setting without Settings.select_loop over to
identify_anchored here. The revised Algorithm 1 (arms S, SL, S2: identify.identify and identify.passes) uses none of
this module, so the standalone code leaves it out. The code below is the earlier identify.py's, moved unchanged, except
that refine no longer holds the revised Algorithm 1's passes (they are identify.passes).

Lines of the earlier Algorithm 1 and where they are:
  0-3   the gate, the model, the builders, the first tree (identify.solve)
  4-8   anchors = decided groupings (labels.py); the anchored universe (anchors.py); the tree MIQP over it with every
        anchor required; pricing and a re-solve (identify.price); until the stopping rule holds or `rounds` searches
        were made (refine, which the earlier Algorithm 2, method/probe.py, also calls at every gate); with
        Settings.node_swap, line swaps at their own nodes after pricing (identify.swaps)
  9-11  labels of the last tree
  12    with a load: its path, its places (identify.place_costs), and its evidence with bounds (identify.evidence)
"""
from __future__ import annotations

from collections import Counter
from dataclasses import asdict
import time

import gurobipy as gp
import numpy as np

from .anchors import anchored_universe
from .builders import builder_trees
from .identify import Settings, evidence, place_costs, place_load, price, solve, swaps, with_load
from .labels import DECIDED, grouping, label_groupings
from .model import Fitter, Model, balance, load_share
from .search import PRICING_TOL
from .sets import canonical, lines_of


def improving_flip(labels, domain, require, model):
    """Deduplicate already refitted flip witnesses, then select one feasible in this solve's domain.
    The recorded gains are in H units. Adoption uses the single-addition tolerance in crit units."""
    gains = {}
    for label in labels.values():
        high = label["gap"][1]
        if high is not None and high < 0 and label["rival"] is not None:
            candidate = canonical(label["rival"])
            gains[candidate] = max(gains.get(candidate, 0.), -high)
    allowed = set(domain)
    eligible = {c: g for c, g in gains.items() if g > PRICING_TOL*model.N/2 and allowed.issuperset(c)
                and all(any(line in c for line in group) for group in require)}
    best = max(eligible, key=eligible.get, default=None)
    return best, dict(count=len(gains), eligible=len(eligible), best_gain_H=max(gains.values(), default=0.),
                      eligible_gain_H=eligible.get(best, 0.))


def scope(rounds):
    """The certificate's scope after the last search round: single-line pricing complete, a paying line left (repair
    limit), or incomplete (a node unproved). restricted refers to the recorded domain and gap tolerance of
    the final restricted solve, including a re-solve on the pool enlarged by pricing when one occurred."""
    last = next((x for x in reversed(rounds) if "price" in x), None)
    if last is None:
        return dict(single_line="not priced", restricted=False, restricted_round=None, restricted_solve=None)
    price_info = last["price"]
    final_adoption = rounds[-1].get("flip_witness", {}).get("action") == "adopted"
    single = "complete" if price_info["certified"] else "incomplete"
    if final_adoption or price_info.get("disabled"):
        single = "not priced"
    elif price_info["still_paying"] is not None:
        single = "paying line left"
    # Older saved rounds have no post-pricing solve record; their only available domain is the earlier solve.
    repeated = price_info.get("re_solve") is not None
    final_solve = price_info["re_solve"] if repeated else last["solve"]
    closed = final_solve.get("gap_closed")
    if closed is None or final_adoption:
        value = rounds[-1]["label_info"]["crit"] if final_adoption else final_solve.get("crit")
        bound = final_solve.get("bound")
        statuses = (gp.GRB.OPTIMAL, gp.GRB.TIME_LIMIT) if final_adoption else (gp.GRB.OPTIMAL,)
        closed = (final_solve.get("status") in statuses and value is not None and bound is not None
                  and 0. <= value-bound <= max(1e-7, 1e-4*abs(value)))
    return dict(single_line=single, restricted=closed, restricted_round=last["round"],
                restricted_solve="price.re_solve" if repeated else "solve")


# ------------------------------------------------------------------ the earlier Algorithm 1
def identify_anchored(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), log=None, *, paired_first=None):
    """The earlier Algorithm 1 on all slots of one feeder (P, Q, Y = V0^2 - V^2: T x n; V0sq: T; Ppcc, Qpcc: T or None).

    Returns dict(gate, tree (meter groupings), lines and pool (over all leaves), anchors, labels, rounds, stop, scope,
    model) and, with a load, dict(path, places, evidence) as well."""
    say = log or (lambda *_: None)
    started = time.perf_counter()
    P, Q, Y, V0sq = (np.asarray(a, float) for a in (P, Q, Y, V0sq))
    n = P.shape[1]
    u, gate = None, dict(share=None, threshold=st.gate, load=False)
    if Ppcc is not None:                                                     # line 0: the gate
        u = balance(P, Q, Y, V0sq, np.asarray(Ppcc, float), np.asarray(Qpcc, float))
        gate.update(share=load_share(P, u), load=abs(load_share(P, u)) >= st.gate)
        if not gate["load"]:
            u = None
    say(f"  gate: share {gate['share']}, load modelled: {gate['load']}")
    model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)                     # line 1
    load = u is not None
    seconds = st.short_seconds if n <= st.large_n else st.long_seconds
    timing = dict(model=time.perf_counter()-started)

    trees = builder_trees(P, Q, Y, V0sq, u)                                  # line 2
    groupings = canonical(C for t in trees for C in t)
    if st.first_votes > 1 and not load:
        votes = Counter(C for t in trees for C in set(canonical(t)))
        groupings = canonical(C for C in groupings if votes[C] >= st.first_votes)
    if load:
        pool = with_load(groupings, n)
        starts = [frozenset(place_load(model, t)[0]) for t in trees]
    else:
        pool, starts = groupings, [frozenset(t) for t in trees]

    t0 = time.perf_counter()
    priced = st.first_extra > 0. and not load
    if priced:                                                               # line 3 with the first solve's price
        tree, first = solve(model, pool, list(dict.fromkeys(starts)), seconds, st,
                            extra=first_price(model, trees, pool, st))
    elif paired_first is None:
        tree, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)  # line 3
    else:
        # Experimental branch from a common first solve on the same input and settings.
        # Copy the record because later numerical checks can invalidate its bound.
        from copy import deepcopy
        first = deepcopy(paired_first)
        tree = lines_of(first["tree"], model.leaves)
        fit = Fitter(model, pool)
        if set(first["domain"]["lines"]) != set(lines_of(pool, model.leaves)) or not np.isclose(
                fit.crit(tree), first["crit"], rtol=1e-10, atol=1e-12):
            raise ValueError("Paired initial solve fails the domain or fitted-objective check")
    timing["first_tree"] = time.perf_counter()-t0
    say(f"  first tree: {len(tree)} lines over {first['pool']} candidates, MIQP status {first['status']}")

    r = refine(model, tree, pool, st, say, initial_solve=None if priced else first)    # lines 4-11
    tree, pool, labels, anchors = r["tree"], r["pool"], r["labels"], r["anchors"]
    meter_tree = canonical(g for g in (grouping(C, n) for C in tree) if g)
    out = dict(gate=gate, tree=meter_tree, lines=tree, pool=pool, first=first, anchors=anchors,
               rounds=r["rounds"], stop=r["stop"],
               scope=scope(r["rounds"]), labels=label_rows(labels, anchors),
               model=dict(sigma2=model.sigma2, alpha=model.alpha, gamma=model.gamma, p_s=model.p_s, N=model.N,
                          crit=Fitter(model, tree).crit(tree)), settings=asdict(st))
    if load:                                                                 # line 12
        out["places"] = [(gap, str(D)) for gap, D, _ in place_costs(model, meter_tree)]
        out["path"] = [list(tuple(i for i in C if i < n)) for C in sorted(tree, key=len, reverse=True) if n in C]
        if st.evidence:
            out["evidence"] = evidence(model, tree, pool, seconds, st)
    timing["total"] = time.perf_counter()-started
    out["timing"] = timing
    return out


def refine(model, tree, pool, st, say=lambda *_: None, *, initial_solve=None):
    """Lines 4-11 from a tree and a pool: label, take the decided groupings as anchors, solve over the anchored universe
    with every anchor required, price; until the stopping rule (Lemma 3) holds or `rounds` searches were made.
    The earlier Algorithm 2 calls it at every gate on all data so far. Returns dict(tree, pool, labels, anchors, rounds,
    stop)."""
    n, load = model.n, model.leaves > model.n
    seconds = st.short_seconds if n <= st.large_n else st.long_seconds
    rounds, previous, stop = [], None, None
    last_domain, last_require, last_solve = pool, (), initial_solve

    def label_current(tree, pool):
        if not st.labels:                                   # the ablation: no labels, no anchors
            linfo = dict(crit=Fitter(model, tree).crit(tree), skipped=True)
            return {}, canonical([]), dict(lines=len(tree), anchors=0, pool=len(pool), label_info=linfo, labels={})
        labels, linfo = label_groupings(model, tree, pool, st.m, st.flip_seconds or seconds, st.seed, say, st.tighten)
        if last_solve is not None and last_solve.get("bound") is not None:
            rival, info = improving_flip(labels, last_domain, last_require, model)
            if rival is not None:
                value = linfo["crit"]-info["eligible_gain_H"]/(model.N/2)
                if last_solve["bound"] > value+1e-5*(1.+abs(value)):
                    last_solve["flip_bound_conflict"] = dict(bound=last_solve["bound"], witness_crit=value)
                    last_solve.update(status=gp.GRB.NUMERIC, bound=None, gap_closed=False)
        anchors = canonical(M for M, l in labels.items() if l["inside"] and l["label"] == DECIDED)
        details = dict(lines=len(tree), anchors=len(anchors), pool=len(pool), label_info=linfo,
                      labels=dict(Counter(l["label"] for l in labels.values() if l["inside"])))
        return labels, anchors, details

    for rnd in range(st.rounds+1):
        t0 = time.perf_counter()
        round_start = set(canonical(tree))
        labels, anchors, details = label_current(tree, pool)
        record = dict(round=rnd, **details)
        require = [[M, (*M, n)] if load else [M] for M in anchors]
        say(f"  round {rnd}: {len(tree)} lines, {len(anchors)} anchors, labels {record['labels']}, "
            f"{time.perf_counter()-t0:.0f} s")
        last = rounds[-1] if rounds else None
        if last is not None and anchors == previous and not last["price"]["added"] \
                and last["price"]["certified"] and last["solve"]["gap_closed"] \
                and not last.get("swap", {}).get("swaps"):
            stop = "converged: same anchors, single-line pricing complete, restricted gap closed to tolerance"
        elif rnd == st.rounds:
            stop = "round limit"
        if stop:
            # The last search's lower bound only applies within its saved domain and requirements.
            candidate, witness = improving_flip(labels, last_domain, [*last_require, *require], model)
            record["flip_witness"] = witness
            if candidate is not None:
                record["before_flip_label_info"] = record["label_info"]
                tree = candidate
                labels, anchors, details = label_current(tree, pool)
                record.update(details)
                witness["action"] = "adopted"
                new_require = [[M, (*M, n)] if load else [M] for M in anchors]
                _, remaining = improving_flip(labels, last_domain, [*last_require, *new_require], model)
                record["after_flip_witness"] = remaining
                stop = f"final flip witness adopted and relabelled ({'round limit' if rnd == st.rounds else 'stopping check'})"
            rounds.append(record)
            break
        t0 = time.perf_counter()
        meter_pool = [g for g in (grouping(C, n) for C in pool) if g]
        meter_universe, uinfo = anchored_universe(anchors, n, meter_pool, st.K)
        universe = lines_of([*(with_load(meter_universe, n) if load else meter_universe), *tree], model.leaves)
        candidate, witness = improving_flip(labels, universe, require, model)
        record["flip_witness"] = witness
        starts = [frozenset(tree)]
        if candidate is not None:
            starts.append(frozenset(candidate))
            witness["action"] = "warm_start"
        tree, sinfo = solve(model, universe, starts, seconds, st, require)
        snap = {"solve": [list(C) for C in tree]}                      # the tree after each step (step_trace.py)
        tree, pinfo = price(model, tree, universe, require, seconds, st)
        snap["price"] = [list(C) for C in tree]
        if st.node_swap:
            tree, record["swap"] = swaps(model, tree, require, st)
            snap["swap"] = [list(C) for C in tree]
        record["trees"] = snap
        last_domain = lines_of([*universe, *pinfo["added"]], model.leaves)   # the swapped-in lines lie outside the
        # last solve's domain, so its bound does not cover them (improving_flip checks the domain)
        last_require = require
        last_solve = pinfo["re_solve"] or sinfo
        pool = lines_of([*pool, *universe, *pinfo["added"], *tree], model.leaves)
        record.update(universe=uinfo, solve=sinfo, price=pinfo, search_seconds=time.perf_counter()-t0)
        say(f"  anchored search: {uinfo['lines']} meter lines (k {uinfo['k'][:6]}, {uinfo['big_nodes']} nodes over K), "
            f"MIQP status {sinfo['status']}, priced +{len(pinfo['added'])}, {record['search_seconds']:.0f} s")
        rounds.append(record)
        previous = anchors
        if st.until_stable and set(canonical(tree)) == round_start:
            stop = "stable: a round left the tree unchanged"
            break
    say(f"  stop: {stop}")
    return dict(tree=tree, pool=pool, labels=labels, anchors=anchors, rounds=rounds, stop=stop)


def first_price(model, trees, pool, st):
    """The first solve's extra price per pool line (Settings.first_extra, vote_credit): first_extra - vote_credit x
    (builder trees holding the line), in H units, never below 0, as crit units for solve and tree_miqp."""
    from collections import Counter
    votes = Counter(C for t in trees for C in set(canonical(t)))
    return {C: max(0., st.first_extra-st.vote_credit*votes[C])*2./model.N for C in lines_of(pool, model.leaves)}


def label_rows(labels, anchors):
    """The labels as plain rows (lists, floats), smallest groupings first."""
    return [dict(grouping=list(M), inside=l["inside"], anchor=M in set(anchors), label=l["label"],
                 threshold_excluded=l["threshold_excluded"],
                 gap=[None if g is None else float(g) for g in l["gap"]], status=l["status"],
                 seconds=l["seconds"], rival=None if l["rival"] is None else [list(C) for C in l["rival"]])
            for M, l in sorted(labels.items(), key=lambda kv: (len(kv[0]), kv[0]))]
