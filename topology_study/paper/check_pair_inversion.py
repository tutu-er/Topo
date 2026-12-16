"""Check the information retained by the signed pairs at fixed junctions.

From topology_study after check_fixed_scores.py:
  python -B paper/check_pair_inversion.py --data-root ROOT --scores FILE --output new.json

Uses the original development cases only. Two conditional supports: true
laterals, or the archived first tree. Check whether each true cabinet
appears at some similarity level. This does not select or evaluate a new
topology. Actual voltages are reconstructed only on the 81--83 records.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.optimize import lsq_linear
from check_local_gaps import score_moves

from check_cabinet_derivations import (
    SIGMA, THETA, cabinets, children, coefficients, feeder, gram, initialise_inputs,
    link_counts, ordered, power, rows, singles, tree, valid,
)
import check_fixed_scores as scores

RTOL = 1.e-10


def moments(pq, fixed, groups, c, sigma, response=None):
    """Old columns, pair columns, and response products in the same metric."""
    n = pq[0].shape[1]
    v = frozenset(range(n))
    base = ordered(fixed | singles(v) | {v})
    design = base + groups
    z = np.array([[float(i in g) for i in range(n)] for g in design])
    gamma = 1.-math.sqrt(1.-n*c)
    w = z - gamma*z.mean(1, keepdims=True)
    flows = np.stack([(p-p.mean(0))@z.T for p in pq], axis=-1)*2./sigma
    mat = flows.reshape(len(flows), -1)
    cov = (mat.T@mat)*np.repeat(np.repeat(w@w.T, 2, axis=0), 2, axis=1)
    d = 2*len(base)
    norm = np.sqrt(np.diag(cov[:d, :d]))
    nz = norm > 0
    scaled = cov[:d, :d][nz][:, nz]/np.outer(norm[nz], norm[nz])
    lam, vec = np.linalg.eigh(scaled)
    assert lam[0] > 1.e-11*lam[-1]
    proj = (vec.T/np.sqrt(lam)[:, None])/norm[nz]
    cross = proj@cov[:d, d:][nz]
    reduced = cov[d:, d:] - cross.T@cross
    if response is None:
        target = None
    else:
        values = np.einsum("tj,tjk->jk", response.reshape(len(flows), n)@w.T, flows).ravel()
        target = values[d:] - cross.T@(proj@values[:d][nz])
    return .5*(reduced+reduced.T), target


def inverse(k, y, dim):
    """Minimum norm solution on the measured range. Test the two constant directions."""
    n = k.shape[0]
    ones = np.tile(np.eye(dim), (n//dim, 1))
    assert np.max(np.abs(k@ones)) <= 1.e-7*np.max(np.abs(k))
    lam, v = np.linalg.eigh(k)
    keep = lam > RTOL*lam[-1]
    assert lam[0] >= -RTOL*lam[-1] and int((~keep).sum()) >= dim
    pinv = (v[:, keep]/lam[keep])@v[:, keep].T
    x = pinv@y
    meta = dict(nullity=int((~keep).sum()), extra=int((~keep).sum())-dim,
                largest=lam[-1], smallest=lam[keep][0], condition=lam[-1]/lam[keep][0])
    return x, pinv, meta


def similarity_levels(size, i, j, a, c, pq):
    """Method-of-moments common covariance in the specified impedance direction."""
    u = pq[0]*THETA[0]+pq[1]*THETA[1]
    u = u-u.mean(0)
    n = u.shape[1]
    within = (u*u).sum()/n
    common = (np.sum(u.sum(1)**2)-n*within)/(n*(n-1))
    assert within > common
    omega = max(0., common/(within-common))
    delta = c-omega
    slope = delta/(2.-delta*size.sum())
    out = np.zeros((len(size), len(size), a.shape[1]))
    out[i, j] = out[j, i] = a
    totals = np.einsum("ijd,j->id", out, size)
    return a+slope*(totals[i]+totals[j]), slope


def capture(mask, i, j, scores):
    """Connected internally before any boundary edge arrives. Return strict margin."""
    in_edges = np.where(mask[i] & mask[j])[0]
    outside = mask[i] != mask[j]
    edge = np.max(scores[outside])
    order = in_edges[np.argsort(-scores[in_edges])]
    labels = np.arange(len(mask))
    for key in order:
        u, v = labels[i[key]], labels[j[key]]
        if u == v:
            continue
        labels[labels==v] = u
        if np.all(labels[mask] == u):
            return scores[key]-edge
    raise ValueError("missing internal edge")


def comparisons(kids, i, j, missing, g, target, k, pinv, direct, inverted):
    """True vs one-child edits at a fixed impedance. Both use the same pair data."""
    mask = np.array([kid <= g for kid in kids])
    choice = (mask[i] & mask[j]).astype(float)
    shifts, edits = [], []
    for index, part in enumerate(kids):
        new = g^part
        if new in target or not valid((target-{g}) | {new}):
            continue
        members = mask.copy()
        members[index] = ~members[index]
        if not 2 <= int(members.sum()) < len(kids):
            continue
        assert frozenset.union(*(child for child, ok in zip(kids, members) if ok)) == new
        shifts.append((members[i] & members[j]).astype(float)-choice)
        edits.append(dict(part=sorted(part), drop=bool(mask[index])))
    assert shifts
    d = np.array(shifts)
    centered = d-d.mean(1, keepdims=True)
    norm2 = np.sum((d@k)*d, axis=1)
    norm_e = np.sum(centered**2, axis=1)
    var_e = np.sum((centered@pinv)*centered, axis=1)
    assert np.min(norm2) > 0. and np.min(var_e) > 0.
    rg = .5*np.sqrt(norm2)
    ri = .5*norm_e/np.sqrt(var_e)
    assert np.min(rg-ri) > -1.e-7
    metric = norm2[:, None]*.5 - d@(direct-(k@missing)[:, None])
    plain = norm_e[:, None]*.5 - centered@(inverted-missing[:, None])
    assert np.max(np.abs(metric[:, 0]-.5*norm2)) < 1.e-6
    assert np.max(np.abs(plain[:, 0]-.5*norm_e)) < 1.e-6
    assert np.max(np.abs(metric - (norm2[:, None]*.5-d@k@(inverted-missing[:, None])))) < 1.e-6
    for h, item in enumerate(edits):
        item.update(r_metric=rg[h], r_plain=ri[h], metric=metric[h].tolist(), plain=plain[h].tolist())
    return edits


def new_fit(cov, rhs):
    """Fit one or two cabinet impedances to [0,1]. Return the reduction and its gap."""
    a = np.linalg.cholesky((cov+cov.T)*.5)
    solution = lsq_linear(a.T, np.linalg.solve(a, rhs), bounds=(0., 1.), method="bvls", tol=1.e-13)
    assert solution.success
    x = np.clip(solution.x, 0., 1.)
    g = rhs-cov@x
    gap = np.maximum(g, 0.).sum()-g@x
    assert -1.e-10 <= gap < 1.e-6
    return x@(rhs-.5*cov@x), max(gap, 0.)


def profile(kids, refs, g, gram0, response, inverted, pairs, edits):
    """At the same two candidates, refit both cabinet coordinates independently."""
    def pair_scores(cabs):
        mat = np.array([[float(p <= h) for h in cabs] for p in pairs])
        unweighted = np.kron(mat-mat.mean(axis=0), np.eye(2))
        link = np.kron(mat, np.eye(2))
        cov = link.T@gram0@link
        projected = link.T@response
        assert np.max(np.abs(projected-link.T@(gram0@inverted))) < 1.e-4
        return (new_fit(cov, projected),
                new_fit(unweighted.T@unweighted, unweighted.T@inverted))
    baseline = pair_scores(refs)
    for e in edits:
        part = frozenset(e["part"])
        assert part in kids
        rival = pair_scores([h if h != g else h^part for h in refs])
        for label, (a, ga), (b, gb) in zip(("projected", "direct"), baseline, rival):
            assert a-b-gb > 1.e-10 or a+ga-b < -1.e-10
            e[label] = a-b
            e[label+"_gap"] = ga+gb


def original_scores(inp, target, refs, stats):
    """All impedances bounded, actual H. Verify each negative result by a direct fit."""
    base, fr = scores.fit(*inp, target)
    assert len(stats) == 1 and len(stats[0]["targets"]) == len(refs)
    plans = {}
    for group, node in zip(ordered(refs), stats[0]["targets"]):
        assert node["size"] == len(group)
        for e in node["edits"]:
            new = group^frozenset(e["part"])
            candidate = (target-{group})|{new}
            assert len(candidate) == len(target) and valid(candidate) and candidate not in plans
            plans[candidate] = e
    values = score_moves(inp, target, fr, list(plans))
    for candidate, e in plans.items():
        value, gap, _ = values[candidate]
        delta = value-base["score"]
        assert delta-gap > 1.e-6 or delta+base["gap"] < -1.e-6
        e.update(bounded=delta, bounded_gap=gap+base["gap"])
        if delta < 0. or e["projected"] < 0. or abs(delta)<.1:
            fit = scores.fit(*inp, candidate)[0]
            assert abs(fit["score"]-value) < 1.e-5
            e["check"] = fit["score"]-base["score"]
            e["parts"] = {k:fit["parts"][k]-base["parts"][k] for k in fit["parts"]}


def analyze(f, fixed, kids, refs, target, pq, coef, mode, model=None, signal=None):
    """Compare the uncorrected similarity, exchangeable correction and joint inversion."""
    n = f.n
    d = len(kids)
    i, j = np.triu_indices(d, 1)
    pairs = [kids[p]|kids[q] for p, q in zip(i, j)]
    groups = ordered(target-fixed)
    weights = np.hstack([coef[g] for g in groups])
    m = len(weights)
    if model is None:
        c, sigma = 1./(n+1.), SIGMA
    else:
        c = model.gamma*(2.-model.gamma)/n
        sigma = math.sqrt(model.sigma2)
    k, b = moments(pq, fixed, groups+pairs, c, sigma, None if signal is None else signal[0])
    if model is None:
        expected = gram(pq, fixed, groups+pairs)
        assert np.max(np.abs(k-2.*expected)) < 1.e-7*np.max(np.abs(k))
    yy = k[m:, :m]@weights
    q = np.column_stack([yy] if b is None else [yy, b[m:]])
    gram0 = k[m:, m:]
    mapping = np.kron(np.eye(len(i)), THETA[:, None])
    signal0 = mapping.T@q
    simple = mapping.T@gram0@mapping
    full, _, inf2 = inverse(gram0, q, 2)
    one, inv1, inf1 = inverse(simple, signal0, 1)
    two = (mapping.T@full)/(THETA@THETA)
    sizes = np.array([len(g) for g in kids], dtype=float)
    raw = signal0/(sizes[i]*sizes[j])[:, None]
    adjusted, slope = similarity_levels(sizes, i, j, raw, c, pq)
    fields = dict(raw=raw, adjusted=adjusted, independent=two, common=one)
    report = dict(d=d, pairs=len(i), mode=mode, full=inf2, simple=inf1, slope=slope, targets=[])
    if mode == "laterals":
        actual = np.array([float(sum(s <= g for g in refs)) for s in pairs])
        expected = actual-actual.mean()
        assert np.allclose(simple@actual, signal0[:, 0], atol=1.e-6)
        for label, result, detector in (("simple", one, inf1), ("full", two, inf2)):
            delta = np.max(np.abs(result[:, 0]-expected))
            report[label]["max_error"] = delta
            if detector["extra"] == 0:
                assert delta < 2.e-4
    for g in refs:
        select = np.array([child <= g for child in kids])
        assert frozenset.union(*(s for s, flag in zip(kids, select) if flag)) == g
        scores_out = dict(size=len(g), children=int(select.sum()))
        for label, vals in fields.items():
            out = [capture(select, i, j, level) for level in vals.T]
            scores_out[label] = out
        if mode == "laterals" and inf1["extra"] == 0:
            scores_out["edits"] = comparisons(kids, i, j, actual, g, target, simple, inv1, signal0, one)
            if model is not None:
                assert inf2["extra"] == 0
                profile(kids, refs, g, gram0, q[:, 1], full[:, 1], pairs, scores_out["edits"])
        report["targets"].append(scores_out)
    return report

def compare(f, pq, start, observation):
    target = tree(f.truth()[0])
    v = frozenset(range(f.n))
    ref = cabinets(target)
    out = dict(name=f.name, n=f.n, hours=f.hours, seed=f.seed, total=len(ref))
    if not ref:
        return out
    coef = coefficients(f)
    assert all(np.linalg.norm(coef[g]-THETA) < 1.e-10 for g in ref)
    measured = None
    if observation:
        inp, info, *_ = scores.measured(f, None, "passive", None)
        assert info["obs_sha256"] == observation
        assert all(np.array_equal(a, b) for a, b in zip(pq, inp[2]))
        measured = inp[:2]
        out["digest"] = observation
    for mode, fixed in [("laterals", target-ref), ("first", start)]:
        if fixed is None:
            continue
        assert not ref & fixed
        groups = children(fixed, v)
        by_parent = defaultdict(list)
        for g in ordered(ref):
            if valid(fixed | {g}):
                by_parent[min((p for p in groups if g < p), key=len)].append(g)
        entry = {}
        for key, settings in (("nominal", ()), ("observed", measured)):
            if settings is None:
                continue
            stats = [analyze(f, fixed, groups[p], refs, target, pq, coef, mode, *settings)
                     for p, refs in by_parent.items()]
            if key == "observed" and mode == "laterals":
                original_scores(inp, target, ref, stats)
            entry[key] = stats
            if key == "nominal":
                lines = [t for s in stats for t in s["targets"]]
                assert [len(ref), len(lines), sum(int(t["raw"][0]>0.) for t in lines)] == link_counts(f, pq, fixed)
        out[mode] = entry
    return out


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("scores", "output", "data-root"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--progress", type=Path)
    args = parser.parse_args()
    for path in (args.output, args.progress):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    data = json.loads(args.scores.read_bytes())
    assert data["script_sha256"] == hashlib.sha256(Path(scores.__file__).read_bytes()).hexdigest()
    digest = {(h, r["name"]): r.get("passive", r)["scale"]["obs_sha256"]
              for h, items in ((144, data["cases"]), (192, data["eight"])) for r in items}
    cases = []
    start = time.perf_counter()
    if args.progress:
        args.progress.touch(exist_ok=False)
    for days in (6, 8):
        archive = rows("phaseM/xd_"+str(days)+"d")
        matched = rows("phaseN/abl_XDrep" if days == 8 else "phaseO/o_6d_XD")
        for name, row in sorted(archive.items()):
            f = feeder(row)
            observed = digest.get((f.hours, name))
            assert (observed is not None) == (81 <= f.seed <= 83)
            first = None
            if observed:
                assert matched[name]["feeder"] == row["feeder"]
                first = tree(matched[name]["arms"]["XD"]["trace"]["first"]["tree"])
            record = compare(f, power(f), first, observed)
            cases.append(record)
            if args.progress:
                with args.progress.open("a", encoding="utf8") as out:
                    print(json.dumps(record, allow_nan=False, default=lambda v: v.item()), file=out)
            if len(cases)%8 == 0:
                print(len(cases), f.hours, f.name, round(time.perf_counter()-start, 2), flush=True)
    assert len(cases) == 192
    report = dict(cases=cases, relative=RTOL, seconds=time.perf_counter()-start,
                  script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  scores_sha256=hashlib.sha256(args.scores.read_bytes()).hexdigest())
    with args.output.open("x", encoding="utf8") as stream:
        json.dump(report, stream, allow_nan=False, default=lambda v: v.item())


if __name__ == "__main__":
    main()
