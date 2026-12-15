"""Check the 74-meter two-cabinet comparison with heterogeneous power profiles.

From topology_study, after the fixed-tree and stop checks:
  python -B paper/check_power_balance.py --data-root ROOT --stops STOPS --output new.json

The old supports are all true laterals and stay fixed. This tests a specified
gain calculation, without an identification pass or a change in decision rules.
Phase M supplies the power profiles for both blocks. The bounded comparison
uses the same phase O records and observation hashes as the stop check.
"""

from __future__ import annotations

import argparse
from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np

from check_cabinet_derivations import (
    THETA, cabinets, children, feeder, gain, gram, initialise_inputs, kept,
    ordered, power, rows, tree,
)
from check_correlation_limit import SIZES
import check_fixed_scores as scores
import check_insertion_envelopes as ins
import check_root_replacements as roots


def nominal(pq, fixed, kids, a, b):
    """Score all unions via an exact algebraic sum of old-line residualised pair columns."""
    d = len(kids)
    i, j = np.triu_indices(d, 1)
    edges = (1 << i)+(1 << j)
    pairs = [kids[x]|kids[y] for x, y in zip(i, j)]
    k = gram(pq, fixed, pairs + [a, b, a|b])
    signal = np.r_[THETA, THETA, 0., 0.]
    projected = k[-6:, -6:]
    cross = k[:-6, -6:] @ signal
    # Verify the linear identity for both true groups and their union
    # against a separate Gram block built from those groups directly.
    z = np.array([[float(p <= s) for p in pairs] for s in (a, b, a|b)])
    z = np.kron(z, np.eye(2))
    assert np.max(abs(z @ k[:-6, :-6] @ z.T-projected)) < 1.e-6*np.max(abs(projected))
    assert np.max(abs(z @ cross-projected @ signal)) < 1.e-6*np.max(abs(cross))

    # Verify the four-coordinate sum of squares against the two-ray test.
    u = np.zeros((6, 2))
    u[:2, 0] = u[2:4, 1] = THETA
    t = u.T @ projected @ u
    scale = np.sqrt(np.diag(t))
    r, c = max(scale)/min(scale), t[0, 1]/np.prod(scale)
    g = t.sum()
    rays = np.maximum(t.sum(1), 0.)**2/np.diag(t)
    known = [gain(projected, signal, s) for s in range(3)]
    assert np.min(np.array(known[:2])-rays) > -1.e-6
    balance = math.sqrt(1.-c*c)-c-r
    assert abs(g-2*max(rays)-min(scale)**2*(1-c*c-(r+c)**2)) < 1.e-7
    assert (balance > 0.) == (g > 2*max(rays))

    # One row per union. The first two entries give the linear product and
    # the last three its two by two Gram matrix after eliminating old lines.
    table = np.zeros((1 << d, 5))
    table[edges, :2] = cross.reshape(-1, 2)
    mask = (edges[:, None] | edges).ravel()
    for m, (i, j) in enumerate(((0, 0), (0, 1), (1, 1)), 2):
        np.add.at(table[:, m], mask, k[i:-6:2, j:-6:2].ravel())
    for m in range(d):
        line = table.reshape(-1, 2, 1 << m, 5)
        line[:, 1] += line[:, 0]
    best = np.full(1 << d, -np.inf)
    for offset in range(0, 1 << d, 1 << 16):
        ix = np.arange(offset, offset+(1 << 16))
        ix = ix[(np.bitwise_count(ix) >= 2) & (ix < len(table)-1)]
        h, l, m, n, o = table[ix].T
        det = m*o-n*n
        assert np.all(m > 0) and np.all(o > 0) and np.min(det/(m*o)) > 1.e-10
        x, y = (o*h-n*l)/det, (m*l-n*h)/det
        both = (x >= 0.) & (y >= 0.)
        best[ix] = np.where(both, x*h+y*l,
                            np.maximum(np.maximum(h, 0.)**2/m, np.maximum(l, 0.)**2/o))
    assert np.isfinite(best).sum() == 2**d-d-2
    top = int(np.argmax(best))
    line = ins.sets_of(kids, [top])[0]
    h = gram(pq, fixed, [a, b, line])
    val = gain(h, signal, 2)
    assert abs(best[top]-val) < 1.e-6
    second = np.partition(best, -2)[-2]
    assert val > second+1.e-6
    assert val <= g+1.e-6 and val >= max(known)-1.e-6
    for j, s in enumerate((a,b,a|b)):
        pos = sum(1 << n for n, q in enumerate(kids) if q <= s)
        assert abs(best[pos]-known[j]) < 1.e-6
    return dict(r=r, cosine=c, norm=scale.tolist(), dot=t[0, 1], balance=balance, rays=rays.tolist(),
                truth=known, together=g, winner=sorted(line), raw=val, runner=second, count=int(np.isfinite(best).sum()))


def measured(case, fixed, kids, a, b, predicted, digest):
    inp, meta, *_ = scores.measured(case, None, "passive", None)
    if digest:
        assert meta["obs_sha256"] == digest
    assert set(inp[3]) == fixed|{a,b}
    v = frozenset(range(case.n))
    base, frame = scores.fit(*inp, fixed)
    beta = math.log(inp[0].N)-1.96
    one = roots.score_one(inp, fixed, frame, kids)
    q = frozenset(one["winner"])

    def evaluate(groups):
        trial = scores.fit(*inp, fixed|groups)[0]
        result = scores.diff(base, trial)
        result["raw"] = result["score"]+len(groups)*beta
        assert abs(result["charge"]+len(groups)*beta) < 1.e-7
        return result

    named = dict(A={a}, B={b}, union={a|b}, AB={a,b}, single={q}, power={frozenset(predicted["winner"])})
    gains = {k: evaluate(g) for k, g in named.items()}
    j = gains["AB"]["raw"]
    assert abs(gains["AB"]["nominal"]-predicted["together"]) < 1.e-6
    assert abs(gains["single"]["raw"]-one["lower"]) < ins.GUARD
    # A feasible pair fixes a lower bound. Rule out any improvement
    # to that pair on the original box-constrained score.
    result = roots.score_two(inp, fixed, base, frame, kids, j-.05)
    hits = result.pop("rivals")
    top = hits[0]
    other = max([result["discarded"]]+[r["upper"] for r in hits[1:]])
    assert j < top["lower"]+ins.GUARD
    assert top["lower"] > other+ins.GUARD
    assert top["upper"]-top["lower"] < ins.GUARD
    pair = roots.support(top)
    gains["pair"] = evaluate(pair)
    assert abs(top["lower"]-gains["pair"]["raw"]) < ins.GUARD
    true_rank = [s for s, r in enumerate(hits, 1) if roots.support(r)=={a,b}]
    assert len(true_rank) == 1
    # Rank relative to the specified pair must also be separated from rounding.
    assert all(abs(j-r["lower"]) > ins.GUARD for r in hits if roots.support(r)!={a,b})
    assert result["discarded"] < j-ins.GUARD
    assert top["lower"] > 2*one["upper"]+ins.GUARD or top["upper"] < 2*one["lower"]-ins.GUARD
    return dict(digest=meta["obs_sha256"], beta=beta, one=one, two=top, proof=result, other=other,
                gains=gains, rank=true_rank[0], match=kept(fixed|pair, inp[3], v),
                keeps_one=q in pair, eq=pair=={a,b})


def cases(old, include_extra=False):
    checks = {(r["hours"], r["name"]): r["digest"] for r in old["cases"]}
    for days in (6, 8):
        data = rows("phaseM/xd_"+str(days)+"d")
        subset = rows("phaseO/o_"+str(days)+"d_XD")
        for name, record in sorted(data.items()):
            f = feeder(record)
            if f.n != 74:
                continue
            assert f.hours == days*24
            if f.seed <= 83:
                assert record["feeder"] == subset[name]["feeder"]
                assert record["arms"]["XD"]["tree"] == subset[name]["arms"]["XD"]["tree"]
                digest = checks[f.hours, name]
            else:
                digest = None
            yield f, record, digest, False
            if include_extra and days == 8 and f.seed == 81 and "M2p_1" in name:
                yield replace(f, pf=()), record, None, True


def compute(f, row, digest, diagnostic=False):
    v = frozenset(range(f.n))
    truth = tree(f.truth()[0])
    a, b = ordered(cabinets(truth))
    fixed = truth - {a,b}
    kids = children(fixed, v)[v]
    assert not a&b and (len(a),len(b)) == (22,31)
    assert tuple(tuple(sorted(len(g) for g in kids if g <= r)) for r in (a,b,v-(a|b))) == SIZES
    est = tree(row["arms"]["XD"]["tree"])
    out = dict(name=f.name, seed=f.seed, hours=f.hours, diagnostic=diagnostic, a=sorted(a), b=sorted(b),
               forecast=nominal(power(f), fixed, kids, a, b))
    if not diagnostic:
        out["estimate"] = list(map(sorted, ordered(cabinets(est))))
        out["kept"] = kept(est, truth, v)
    if digest or diagnostic:
        out["fit"] = measured(f, fixed, kids, a, b, out["forecast"], digest)
    return out


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--stops", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--progress", type=Path)
    options = parser.parse_args()
    for path in (options.output, options.progress):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(options.data_root)
    old = json.loads(options.stops.read_bytes())
    start = time.perf_counter()
    errors, output = [], []
    for j, (f, rec, reference, extra) in enumerate(cases(old, True), 1):
        print(j, f.hours, f.name, "diagnostic" if extra else "", end=" ", flush=True)
        try:
            result = compute(f, rec, reference, extra)
        except (AssertionError, ValueError, np.linalg.LinAlgError) as problem:
            import traceback
            traceback.print_exc()
            errors.append((f.hours, f.name, extra, repr(problem)))
            continue
        output.append(result)
        if options.progress:
            with options.progress.open("a", encoding="utf8") as progress:
                print(json.dumps(result, allow_nan=False, default=lambda x:x.item()), file=progress)
        print(result.get("fit",{}).get("rank"), round(time.perf_counter()-start, 2), flush=True)
    assert not errors, errors
    assert len(output)==49 and sum("fit" in r for r in output)==25
    deps = ["check_cabinet_derivations", "check_fixed_scores", "check_insertion_envelopes",
            "check_sibling_bounds", "check_root_replacements", "check_correlation_limit"]
    summary = dict(cases=output, script_sha256=digest(__file__), stops_sha256=digest(options.stops),
                   sources={k:digest(Path(__file__).with_name(k+".py")) for k in deps},
                   seconds=time.perf_counter()-start)
    with options.output.open("x", encoding="utf8") as f:
        json.dump(summary, f, allow_nan=False, default=lambda x:x.item())


if __name__ == "__main__":
    main()
