"""Arithmetic checks for the cabinet analysis in procedure.tex, restricted to existing dev rows.

From topology_study, run python -B paper/check_cabinet_derivations.py in the project
environment. If using a separate data checkout, pass --data-root <checkout root>.
--pool-only skips the original power profiles. --details prints the individual scores.
No power flow, model fit to voltages, identification, solver call or output file.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from dataclasses import fields, replace
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

STUDY = Path(__file__).resolve().parents[1]
ARCHIVE = STUDY / "experiments" / "node_miqp"
sys.path.insert(0, str(STUDY))
from ptid.cases import edp, physics
from ptid.method.mast import agreement
from ptid.runs import main_cases as mc, node_study as ns

# Nominal constants are fixed by the generator. No measured voltages enter the predictor.
SIGMA = 0.001
ZBASE = ns.BASE_KV ** 2 / ns.BASE_MVA
THETA = np.array([0.0025, 0.001]) / ZBASE


def tree(groups):
    return frozenset(map(frozenset, groups))


def ordered(groups):
    return sorted(groups, key=lambda g: (len(g), sorted(g)))


def valid(groups):
    return not any(a & b and a - b and b - a for a, b in combinations(groups, 2))


def cabinets(groups):
    return frozenset(g for g in groups if sum(h < g for h in groups) >= 2)


def singles(v):
    return frozenset(frozenset([i]) for i in v)


def children(groups, v):
    family = groups | singles(v) | {v}
    out = {g: [] for g in family}
    for c in ordered(family - {v}):
        out[min((g for g in family if c < g), key=len)].append(c)
    return out


def kept(groups, truth, v):
    return len(agreement(groups, truth, len(v))[2])


def vote(row, minimum=3):
    votes = Counter(g for t in row["builder_trees"].values() for g in tree(t))
    return frozenset(g for g, k in votes.items() if k >= minimum)


def rows(pattern):
    out = {}
    for suffix in ("81", "8286" if "phaseM/" in pattern else "8283"):
        for line in (ARCHIVE / f"{pattern}_s{suffix}.jsonl").read_text(encoding="utf8").splitlines():
            r = json.loads(line)
            name = r["feeder"] if isinstance(r["feeder"], str) else r["feeder"]["name"]
            assert name not in out
            out[name] = r
    assert len(out) == (96 if "phaseM/" in pattern else 48)
    return out


def feeder(row):
    f = row["feeder"]
    attrs = {c.name: f[c.name] for c in fields(mc.Case)}
    attrs["kids"] = tuple(map(tuple, f["kids"]))
    a = mc.Case(**attrs)
    assert a.name == f["name"] and a.pool == "dev" and 81 <= a.seed <= 86
    assert not a.hidden and not row["load_modelled"] and row["p_s"]["used"] == 2
    return a


def pool_limit(pool, truth, v):
    """Match disjoint subtrees, retaining a witness set and a laminar pool tree."""
    pieces = ordered(pool | singles(v))
    kids = children(truth, v)
    bits = {p: sum(1 << i for i in p) for p in pieces}

    @lru_cache(None)
    def value(c, p):
        if len(c & p) <= 1:
            return c & p, frozenset()
        best = (frozenset(), frozenset())
        choices = []
        for child in kids[c]:
            if p != v:
                skip = value(child, p)
                if len(skip[0]) > len(best[0]):
                    best = skip
            row = []
            for q in pieces:
                if not q < p or not child & q:
                    continue
                # A smaller branch with at least as many agreements dominates q.
                if any(s < q and w >= len(child & q) for w, s in row):
                    continue
                size = len(value(child, q)[0])
                if not any(s < q and w >= size for w, s in row):
                    row.append((size, q))
            if row:
                choices.append((child, sorted(row, key=lambda a: -a[0])))
        choices.sort(key=lambda a: -a[1][0][0])

        def pack(i, used, retained, witness):
            nonlocal best
            if i == len(choices):
                if len(retained) > len(best[0]):
                    best = retained, witness
                return
            upper = len(retained) + sum(next((w for w, q in r if not bits[q] & used), 0)
                                        for _, r in choices[i:])
            if upper <= len(best[0]):
                return
            child, row = choices[i]
            for _, q in row:
                if not bits[q] & used:
                    keep, chosen = value(child, q)
                    pack(i + 1, used | bits[q], retained | keep, witness | chosen | ({q} if len(q) > 1 else set()))
                    if upper <= len(best[0]):
                        return
            pack(i + 1, used, retained, witness)

        pack(0, 0, frozenset(), frozenset())
        return best

    keep, chosen = value(v, v)
    assert chosen <= pool and valid(chosen)
    assert {g & keep for g in chosen if len(g & keep) > 1} == {g & keep for g in truth if len(g & keep) > 1}
    value.cache_clear()
    return len(keep)


def budgets(pool, truth, v, b=5):
    """Unlimited small groups. Bound one arbitrary large addition and exhibit equality."""
    big = ordered(g for g in truth if len(g) > b)
    assert frozenset(big) == cabinets(truth) and len(big) <= 2
    zero = 0
    for reps in product([None] + [s for s in pool if len(s) > b], repeat=len(big)):
        if not valid([s for s in reps if s]):
            continue
        keep = v - set().union(*(g ^ s for g, s in zip(big, reps) if s))
        shrink = [g for g, s in zip(big, reps) if not s]
        cost = sum(max(0, len(g & keep) - b) for g in shrink if not any(g < h for h in shrink))
        zero = max(zero, len(keep) - cost)
    if len(big) < 2:
        return zero, len(v)
    costs = [min([len(g) - b] + [len(g ^ s) for s in pool]) for g in big]
    one = len(v) - min(*costs, len(big[0] ^ big[1]))
    assert one == max(pool_limit(pool | (truth - {g}), truth, v) for g in big)
    return zero, one


def pool_panel(eight, six, details):
    arms = {k: rows("phaseN/abl_" + k) for k in ("XDrep", "XD1", "XDG", "SBD")}
    scores = defaultdict(list)
    for day, data in ((8, eight), (6, six)):
        for name, row in data.items():
            f = feeder(row)
            v = frozenset(range(f.n))
            y = tree(f.truth()[0])
            z = tree(row["arms"]["XD"]["tree"])
            p = vote(row)
            h = kept(z, y, v)
            best = pool_limit(p, y, v)
            zero, one = budgets(p, y, v)
            lower = int(h > zero) + int(h > one)
            used = sum(len(g) > 5 for g in z - p)
            assert best <= zero <= one and used >= lower and not p & cabinets(y)
            stats = [f.n, best, zero, one, h, lower, used, len(z & cabinets(y)), int(used == lower)]
            block = 81 if f.seed <= 83 else 84
            scores[day, block].append(stats)
            if details:
                print("limits", day, name, *stats)
            if day == 8 and block == 81:
                n, big, greedy, base = (arms[k][name] for k in ("XDrep", "XD1", "XDG", "SBD"))
                a, a1 = n["arms"]["XD"], big["arms"]["XD1"]
                assert tree(a["tree"]) == z and vote(n) == p and vote(big, 1) == vote(row, 1)
                initial, expanded = (tree(r["trace"]["first"]["tree"]) for r in (a, a1))
                assert initial <= p and expanded <= vote(row, 1)
                sb = tree(base["arms"]["SBD"]["tree"])
                g = tree(greedy["arms"]["XDG"]["tree"])
                stopped = any(s["kind"] in ("tree", "node") and s["step"] != "certificate" and
                              s["status"] == 9 for s in a["solve_log"])
                more = [kept(initial, y, v), kept(expanded, y, v), pool_limit(vote(row, 1), y, v),
                        kept(sb, y, v), int(bool(sb - p)), int(kept(g, y, v) == h), int(stopped),
                        int(a1["trace"]["first"]["status"] == 9), len(p & y), len(vote(row, 1) & cabinets(y))]
                scores["first", f.n].append(stats + more)
    print("day/block: n, pool, unlimited small, one new large, XD, required, used, exact cabinets, tight cases")
    for k, v in sorted(scores.items(), key=str):
        if k == ("first", 52):
            print("additional columns: first, first (one vote), limit (one vote), SBD, SBD outside, greedy ties,"
                  " XD timeout, one-vote timeout, true in pool, cabinets with any vote")
        print(k, *np.sum(v, axis=0))


def initialise_inputs(root):
    """Read only the development profiles. Printed hashes identify the local inputs used."""
    path = root / "outputs" / "topology_study" / "edp_profiles.npz"
    mc.PV_DIR = root / "data_external" / "pvgis_oviedo_2019"
    for item in (path, *(mc.PV_DIR / f"{d}.csv" for d in ("east", "south", "west"))):
        print("sha256", item.name, hashlib.sha256(item.read_bytes()).hexdigest())
    dev = edp.load_pool("dev", path)[0]

    def profiles(name):
        assert name == "dev"
        return dev

    mc.pool_profiles = profiles


def power(f):
    """Reconstruct just P and Q with the archived streams, following node_study.Meters.read."""
    p, q, _ = f.loads()
    p, q = (physics.hourly(a)[:f.hours] for a in (p, q))
    m = ns.Meters(f).base
    for i in range(f.hours):
        r = np.random.default_rng([ns.SEED, 4, f.seed, f.n, i])
        p[i] *= 1 + m.p_gain + m.pq_noise * r.normal(size=f.n)
        q[i] *= 1 + m.q_gain + m.pq_noise * r.normal(size=f.n)
    return p, q


def coefficients(f):
    """Convert recorded circuit parameters to coefficients indexed by downstream meters."""
    net, labels = f.network()
    kids = defaultdict(list)
    for line in net["branches"]:
        kids[line["from_bus"]].append(line["to_bus"])

    @lru_cache(None)
    def downstream(bus):
        if bus in labels:
            return frozenset([labels.index(bus)])
        return frozenset().union(*(downstream(c) for c in kids[bus]))

    out = {downstream(e["to_bus"]): np.array([e["r_ohm"], e["x_ohm"]]) / ZBASE for e in net["branches"]}
    assert all(np.allclose(out[frozenset(c)], THETA) for c in f.root_lines())
    return out


def gram(pq, fixed, groups):
    """Gram of the remaining two-column responses after projecting out common lines.

    Include the full trunk and service lines. The normalization makes a squared norm
    equal to a raw reduction in score units. Zero columns may occur at balanced meters.
    """
    p, q = pq
    n = p.shape[1]
    v = frozenset(range(n))
    base = ordered(fixed | singles(v) | {v})
    z = np.zeros((len(base) + len(groups), n))
    for i, g in enumerate(base + groups):
        z[i, list(g)] = 1
    spatial = z @ z.T - np.outer(z.sum(1), z.sum(1)) / (n + 1)
    flows = np.stack([(u - u.mean(0)) @ z.T for u in (p, q)], axis=2).reshape(len(p), -1)
    k = (2 / SIGMA ** 2) * (flows.T @ flows) * spatial.repeat(2, axis=0).repeat(2, axis=1)
    d = 2 * len(base)
    scale = np.sqrt(np.diag(k[:d, :d]))
    live = scale > 0
    a = k[:d, :d][live][:, live] / np.outer(scale[live], scale[live])
    c = k[:d, d:][live] / scale[live, None]
    ev, u = eigh(a)
    positive = ev > 1e-11 * ev[-1]
    comp = (u[:, positive].T @ c) / np.sqrt(ev[positive, None])
    result = k[d:, d:] - comp.T @ comp
    return (result + result.T) / 2


def gain(k, signal, i=0):
    """Nonnegative two-coordinate projection for one proposed line."""
    ix = slice(2 * i, 2 * i + 2)
    a = k[ix, ix]
    b = (k @ signal)[ix]
    coeff = np.linalg.solve(a, b)
    if coeff.min() >= 0:
        return b @ coeff
    return max(b.clip(min=0) ** 2 / a.diagonal())


def response(row, f, pq):
    """Noiseless conditional single-line losses and the union vs separate comparison."""
    y = tree(f.truth()[0])
    roots = [frozenset(c) for c in f.root_lines()]
    assert roots == [frozenset(s["line"]) for s in row["roots"]]
    if not roots:
        return [], {}
    v = frozenset(range(f.n))
    merged = frozenset.union(*roots)
    parallel = merged not in roots
    lines = roots + ([merged] if parallel else [])
    k = gram(pq, y - set(roots), lines)
    s = np.tile(THETA, len(lines))
    if parallel:
        s[-2:] = 0
    both = s @ k @ s
    first = [gain(k, s, i) for i in range(len(roots))]
    beta = math.log(f.hours * f.n) - 1.96
    results = []
    for i, g in enumerate(roots):
        observed = row["roots"][i]["evidence"] + beta
        flow = sum(a[:, list(g)].sum(1) * b for a, b in zip(pq, THETA))
        raw = (2 / SIGMA ** 2) * (len(g) - len(g) ** 2 / (len(v) + 1)) * np.sum((flow - flow.mean()) ** 2)
        estimate = both - first[1 - i] if len(roots) == 2 else both
        results.append((observed, raw, estimate))
    pair = {}
    if len(roots) == 2:
        d = np.kron(np.eye(2), THETA)
        m = d @ k[:4, :4] @ d.T
        pair = dict(corr=m[0, 1] / math.sqrt(m[0, 0] * m[1, 1]), interaction=sum(first) - both)
        if parallel:
            pair["merge"] = gain(k, s, 2) / max(first)
    return results, pair



def link_counts(f, pq, fixed):
    """Count known cabinets appearing as components at some signed pair threshold.

    Use the true missing signal at a specified tree. Test the cut directly. The snapshot
    need not be correct, so exclude targets crossing its lines from the feasible count.
    """
    v = frozenset(range(f.n))
    y = tree(f.truth()[0])
    ref = cabinets(y)
    groups = ordered(y - fixed)
    if not ref:
        return [0, 0, 0]
    assert not ref & fixed
    kids = children(fixed, v)
    coef = coefficients(f)
    signal = np.hstack([coef[g] for g in groups])
    edges = {}
    feasible = hits = 0
    for g in ref:
        if not valid(fixed | {g}):
            continue
        feasible += 1
        parent = min((s for s in kids if g < s), key=len)
        parts = kids[parent]
        if parent not in edges:
            pairs = list(combinations(parts, 2))
            block = gram(pq, fixed, groups + [a | b for a, b in pairs])
            d = len(signal)
            products = ((block[d:, :d] @ signal).reshape(-1, 2) @ THETA) * (SIGMA ** 2 / 4)
            edges[parent] = [(a, b, x / (len(a) * len(b))) for (a, b), x in zip(pairs, products)]
        inside = {c for c in parts if c <= g}
        assert len(inside) >= 2 and frozenset.union(*inside) == g
        boundary = max(x for a, b, x in edges[parent] if (a in inside) != (b in inside))
        # Nodes connected using only edges strictly stronger than any edge leaving g.
        component = {min(inside, key=min)}
        while True:
            more = set()
            for a, b, x in edges[parent]:
                if x > boundary and (a in component or b in component):
                    more.update((a, b))
            assert more <= inside
            if more <= component:
                break
            component |= more
        hits += int(component == inside)
    return [len(ref), feasible, hits]


def pair_signals(f, pq):
    """One missing cabinet. Compare signal at the whole group, each pair and every one-child edit."""
    v = frozenset(range(f.n))
    truth = tree(f.truth()[0])
    observations = []
    for root in f.root_lines():
        g = frozenset(root)
        fixed = truth - {g}
        kids = children(fixed, v)
        parent = min((s for s in kids if g < s), key=len)
        branches = kids[parent]
        d = len(branches)
        pairs = [a | b for a, b in combinations(branches, 2)]
        edits = [g ^ c for c in branches if (g ^ c) not in fixed and 2 <= len(g ^ c) < len(parent)]
        assert d > 9 and g not in pairs and all(valid(fixed | {h}) for h in edits)
        assert all(1 < sum(c <= h for c in branches) < d for h in edits)
        k = gram(pq, fixed, [g] + pairs + edits)
        total = THETA @ k[:2, :2] @ THETA
        # Only the target-to-rival blocks and the individual rival diagonals are needed.
        b = (k[2:, :2] @ THETA).reshape(-1, 2)
        indices = np.arange(2, len(k)).reshape(-1, 2)
        a = k[indices[:, :, None], indices[:, None, :]]
        coeff = np.linalg.solve(a, b[:, :, None])[:, :, 0]
        interior = np.sum(b * coeff, axis=1)
        edge = np.max(b.clip(min=0) ** 2 / a.diagonal(axis1=1, axis2=2), axis=1)
        gains = np.where(coeff.min(axis=1) >= 0, interior, edge)
        gp, ge = gains[:len(pairs)], gains[len(pairs):]
        best = int(gp.argmax())
        assert 0 <= gp[best] <= total + 1e-7 and 0 <= ge.max() <= total + 1e-7
        threshold = math.log(f.hours * f.n) - 1.96 + 0.5 * math.log(2 ** d - d - 2) + f.hours * f.n * 5e-8

        def mass(h):
            return len(h) ** 2 - sum(len(c) ** 2 for c in branches if c <= h)

        def odds(h):
            return mass(h) / (mass(parent) - mass(h))

        # Compare the nearest one-child alternative with the prediction at delta = 0.
        capture = np.array([min(odds(h) / odds(g), odds(g) / odds(h)) for h in edits])
        assert np.sort(ge)[-2] + 1e-8 < ge.max()
        j = int(ge.argmax())
        predicted = np.flatnonzero(abs(capture - capture.max()) < 1e-10)
        assert len({len(edits[i]) for i in predicted}) == 1
        frac = 1 - ge[j] / total
        observations.append((len(g), total, gp[best], pairs[best] < g, total > threshold,
                             gp[best] > threshold, gp[best] / total, frac, 1 - capture.max(),
                             len(g ^ edits[j]) == 1, j in predicted, total * frac, threshold))
    return observations


def transfers(pq, estimate):
    """Order branch transfers using only the output tree, nominal line parameters and powers."""
    v = frozenset(range(pq[0].shape[1]))
    lines = ordered(cabinets(estimate))[::-1]
    if not lines:
        return []
    skeleton = estimate - set(lines)
    kids = children(skeleton, v)[v]
    labels = {c: tuple(c <= g for g in lines) for c in kids}
    destinations = sorted(set(labels.values()))
    assert len(destinations) == len(lines) + 1
    moves = []
    for c in kids:
        for dest in destinations:
            if dest == labels[c]:
                continue
            moved = tuple(g ^ c if a != b else g for g, a, b in zip(lines, labels[c], dest))
            if len(set(moved)) < len(lines) or any(len(g) < 2 or g == v or g in skeleton for g in moved):
                continue
            assert valid(skeleton | set(moved))
            moves.append((c, moved))
    groups = lines + ordered({s for _, moved in moves for s in moved} - set(lines))
    k = gram(pq, skeleton, groups)
    signal = np.zeros(len(k))
    signal[:2 * len(lines)] = np.tile(THETA, len(lines))
    old = signal @ k @ signal
    cross = k @ signal
    ranks = [[] for _ in lines]
    for child, moved in moves:
        cols = [2 * groups.index(g) + j for g in moved for j in (0, 1)]
        b = cross[cols]
        cost = old - b @ np.linalg.solve(k[np.ix_(cols, cols)], b)
        for i, g in enumerate(moved):
            if g != lines[i]:
                ranks[i].append((cost, child, g))
    for r in ranks:
        r.sort(key=lambda a: a[0])
        assert r[0][0] >= -1e-7 and r[1][0] - r[0][0] > 1e-7
    return list(zip(lines, ranks))


def check_ranks(ranked, ref, arm):
    """Only now compare predictions with the true cabinet sets and the code's certificates."""
    assert arm.get("extra_decided", arm.get("wrong")) == 0
    out = []
    for g, order in ranked:
        cost, child, picked = order[0]
        cert = g in ref and arm["certified"][ref.index(g)]
        wrong = g not in ref
        repairable = wrong and any(s in ref and len(c) == 1 for _, c, s in order)
        first = repairable and len(child) == 1 and picked in ref
        out.append((cost, len(g), cert, wrong, repairable, first))
    return out


def concordance(data, column, label, positive=True):
    a = [r[column] for r in data if r[label] == positive]
    b = [r[column] for r in data if r[label] != positive]
    count = sum((x > y) + 0.5 * (x == y) for x in a for y in b)
    return float(count), len(a) * len(b)


def scans(a, v):
    """Align the flattened wide-node log to the trees seen by generation."""
    idx = 0
    log = a["wide_nodes"]
    for j, (stage, trace) in enumerate(zip(a["passes"], a["trace"]["passes"])):
        fixed = tree(trace["start"])
        for line in stage["added"] + [None]:
            sizes = children(fixed, v)
            wide = [len(s) for s in sizes.values() if len(s) > 9]
            records = log[idx:idx + len(wide)]
            idx += len(wide)
            assert Counter(wide) == Counter(r["children"] for r in records)
            assert all(r["pass_"] == j for r in records)
            g = frozenset(line) if line else None
            yield fixed, g, records, sizes
            if g:
                assert g not in fixed and valid(fixed | {g})
                fixed = fixed | {g}
    assert idx == len(log)


def greedy_comparison(days, details):
    """Compare the first different insertions, then restore the omitted reference cabinets."""
    main = rows(f"phaseO/o_{days}d_XD")
    greedy = rows(f"phaseO/o_{days}d_G")
    changed, matching, tied, stopped = 0, [], 0, 0
    errors = []
    for name, row in main.items():
        f = feeder(row)
        v, y = frozenset(range(f.n)), tree(f.truth()[0])
        other = greedy[name]
        assert row["feeder"] == other["feeder"] and row["load_modelled"] == other["load_modelled"]
        a, b = row["arms"]["XD"], other["arms"]["XDG"]
        xa, xb = tree(a["tree"]), tree(b["tree"])
        left, right = kept(xa, y, v), kept(xb, y, v)
        book_a, book_b = list(scans(a, v)), list(scans(b, v))
        different = next(((i, u, w) for i, (u, w) in enumerate(zip(book_a, book_b)) if u[:2] != w[:2]), None)
        if different:
            changed += 1
            index, u, w = different
            if u[0] == w[0]:
                assert len(u[2]) == len(w[2]) == 1
                x, z = u[2][0], w[2][0]
                assert x["children"] == z["children"] and x["price"] == z["price"]
                assert x["status"] in (2, 9) and z["status"] == "greedy"
                gap = x["gain"] - z["gain"]
                assert gap > 0.001
                matching.append(gap)
                stopped += int(x["status"] == 9)
                tied += int(left == right)
                if details:
                    print("common node", days, name, index, x["children"], x["status"], gap, left - right)
        else:
            assert len(book_a) == len(book_b)
        if left == right:
            continue
        assert different and different[1][0] == different[2][0]
        if days == 6:
            missing = cabinets(y) - xb
            # This is an agreement calculation on final outputs, not a new candidate search.
            assert missing and valid(xb | missing)
            h = kept(xb | missing, y, v)
            errors.append([right, h, left, len(missing), h - right, left - h])
            print("restoring cabinets", name, *errors[-1])
        else:
            errors.append([right, left, left - right])
    print("first different scans, matched, stopped, equal final agreement, min/median/max gain difference",
          days, changed, len(matching), stopped, tied, min(matching), np.median(matching), max(matching))
    print("final differences", days, len(errors), np.sum(errors, axis=0))


def additions(a, v):
    for fixed, g, records, sizes in scans(a, v):
        if not g:
            continue
        parent = min((s for s in sizes if g < s), key=len)
        d = len(sizes[parent])
        if d > 9:
            # Equal widths pay the same price. The accepted proposal must have
            # the largest gain in that class. Ensure that rounding is immaterial.
            matches = sorted((r for r in records if r["children"] == d), key=lambda r: -r["gain"])
            assert len(matches) == 1 or matches[0]["gain"] - matches[1]["gain"] > 0.001
            yield fixed, g, matches[0]


def predicted_gain(pq, coef, y, fixed, g):
    supports = [g] + ordered(y - fixed - {g})
    k = gram(pq, fixed, supports)
    signal = np.hstack([coef.get(c, np.zeros(2)) for c in supports])
    return gain(k, signal)


def check_trace(row, comparison, f, pq, pair, details):
    y = tree(f.truth()[0])
    v = frozenset(range(f.n))
    coef = coefficients(f)
    assert frozenset(coef) == y | singles(v) | {v}
    a = row["arms"]["XD"]
    b = comparison["arms"]["XDP"]
    assert row["feeder"] == comparison["feeder"]
    assert a["trace"]["first"]["tree"] == b["trace"]["first"]["tree"]
    beta = math.log(f.hours * f.n) - 1.96
    scores = []
    for fixed, g, r in additions(a, v):
        pred = predicted_gain(pq, coef, y, fixed, g)
        price = 0.5 * math.log(2 ** r["children"] - r["children"] - 2)
        observed = r["gain"] + beta
        scores.append((observed, pred, r["status"] == 9, pred > beta + price + f.hours * f.n * 5e-8))
        if details:
            print("entry", f.hours, f.name, len(g), observed, pred, r["status"])
    if pair and tree(a["trace"]["first"]["tree"]) == y - cabinets(y):
        order = a["passes"][0]["added"]
        roots = [s["line"] for s in row["roots"]]
        r = a["wide_nodes"][0]
        assert r["children"] == 20 and r["status"] == 2 and len(order) > 0
        observed = None
        if order[0] in roots:
            i = roots.index(order[0])
            assert order[1] == roots[1 - i]
            observed = r["gain"] - row["roots"][i]["evidence"]
            assert any(abs(q["gain"] - row["roots"][1 - i]["evidence"]) <= 0.000501
                       for q in a["wide_nodes"])
        print("matched start", f.hours, f.name, len(order[0]), pair["corr"], pair["interaction"], observed)
    if f.hours == 192:
        priced, free = tree(a["tree"]), tree(b["tree"])
        diff = kept(priced, y, v) - kept(free, y, v)
        if diff:
            print("price change", f.name, diff)
        for fixed, g, r in additions(b, v):
            if g not in (free - priced - y) or diff <= 0:
                continue
            pred = predicted_gain(pq, coef, y, fixed, g)
            matched = any(t == fixed and not c and any(q["children"] == r["children"] and q["gain"] == r["gain"]
                          for q in log) for t, c, log, _ in scans(a, v))
            assert valid(y | {g})
            isolated = len(v) - kept(y | {g}, y, v)
            assert isolated == kept(free - {g}, y, v) - kept(free, y, v)
            print("price contrast", f.name, len(g), len(y - fixed), pred, r["gain"], matched, isolated)
    return scores


def check_power(eight, six, details):
    five = rows("phaseM/xd_x5")
    for days in (8, 6, 5):
        if days != 5:
            xd = rows("phaseN/abl_XDrep" if days == 8 else "phaseO/o_6d_XD")
            unpriced = rows("phaseN/abl_XDP" if days == 8 else "phaseN/abl_XDP_6d")
        for block in (81, 84):
            recovery, rivals, scores, merges, pairs = [], [], [], [], []
            skeleton_links, first_links = [], []
            for name, row in (eight if days == 8 else six).items():
                f = feeder(row)
                if not block <= f.seed < block + 3:
                    continue
                a = row["arms"]["XD"] if days != 5 else five[name]["splits"]["1"]["start"]
                if days == 5:
                    assert a["hours"] == 120
                    f = replace(f, hours=a["hours"])
                pq = power(f)
                estimate = tree(a["tree"])
                ranked = transfers(pq, estimate)
                ref = [frozenset(c) for c in f.root_lines()]
                assert a["found"] == [s in estimate for s in ref]
                audit = check_ranks(ranked, ref, a)
                rivals.extend(audit)
                if details:
                    for (g, order), rec in zip(ranked, audit):
                        print("boundary", days, name, len(g), sorted(order[0][1]), *rec)
                if days == 5:
                    continue
                losses, pair = response(row, f, pq)
                recovery.extend(losses)
                pairs.extend(pair_signals(f, pq))
                truth = tree(f.truth()[0])
                skeleton_links.append(link_counts(f, pq, truth - cabinets(truth)))
                if details:
                    print("conditional", days, name, losses, pair)
                if "merge" in pair:
                    merges.append((float(pair["merge"]), name, len(cabinets(estimate))))
                if block == 81:
                    assert xd[name]["feeder"] == row["feeder"]
                    start = tree(xd[name]["arms"]["XD"]["trace"]["first"]["tree"])
                    first_links.append(link_counts(f, pq, start))
                    scores.extend(check_trace(xd[name], unpriced[name], f, pq, pair, details))
            print("window", days, block, "lines, certified, errors, singleton repairs, first:",
                  len(rivals), *np.sum([r[2:] for r in rivals], axis=0))
            for col in (0, 1):
                print("separation" if col == 0 else "size", "certified vs open", concordance(rivals, col, 2),
                      "correct vs incorrect", concordance(rivals, col, 3, positive=False))
            if recovery:
                t = np.asarray(pairs)
                print("signed pairs: all, compatible, separated at true laterals", np.sum(skeleton_links, axis=0))
                if first_links:
                    print("signed pairs: all, compatible, separated at first tree", np.sum(first_links, axis=0))
                print("best pair inside, full above price, pair above price", *t[:, 3:6].sum(0).astype(int))
                print("median pair fraction", np.median(t[:, 6]))
                print("nearest one-child loss share, median absolute discrepancy, singleton, size and side",
                      np.median(t[:, 7]), np.median(abs(t[:, 7] - t[:, 8])), *t[:, 9:11].sum(0).astype(int))
                if details:
                    for size in sorted(set(t[:, 0])):
                        subset = t[t[:, 0] == size]
                        print("pair", int(size), np.median(subset[:, 1:3], axis=0),
                              int(subset[:, 5].sum()), np.median(subset[:, 6]))
                        print("nearest", int(size), np.median(subset[:, [7, 8, 11, 12]], axis=0),
                              *subset[:, 9:11].sum(0).astype(int))
                actual, raw, adjusted = np.transpose(recovery)
                print("conditional", len(actual), "raw MAE", np.mean(abs(actual - raw)),
                      "adjusted MAE", np.mean(abs(actual - adjusted)), "median relative error",
                      np.median(abs(1 - adjusted / actual)), "correlation", np.corrcoef(actual, adjusted)[0, 1])
                print("merge ranking", len(merges), sorted(merges, reverse=True)[:2])
            if scores:
                actual, adjusted, stopped, pays = np.transpose(scores)
                print("entries", len(scores), "MAE", np.mean(abs(actual - adjusted)), "median relative error",
                      np.median(abs(1 - adjusted / actual)), "correlation", np.corrcoef(actual, adjusted)[0, 1],
                      "timeouts", int(stopped.sum()), "above charge", int(pays.sum()))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pool-only", action="store_true")
    parser.add_argument("--power-only", action="store_true")
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--data-root", type=Path, default=STUDY.parent)
    args = parser.parse_args()
    if args.pool_only and args.power_only:
        parser.error("Choose at most one restriction")
    eight, six = rows("phaseM/xd_8d"), rows("phaseM/xd_6d")
    if not args.power_only:
        pool_panel(eight, six, args.details)
        for days in (6, 8):
            greedy_comparison(days, args.details)
    if not args.pool_only:
        initialise_inputs(args.data_root)
        check_power(eight, six, args.details)


if __name__ == "__main__":
    main()
