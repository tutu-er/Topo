"""Check a residual eigenvector against the recorded insertion opportunities.

From topology_study, after check_stop_contrasts.py:
  python -B paper/check_residual_split.py --data-root ROOT --contrasts FILE --output new.json

This is a fixed-support score diagnostic. The direction and all candidate
supports use only the old fit and the measurements. The final comparison
uses the reference tree after all score calculations. No identification
or probing rule is run or changed.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy.optimize import lsq_linear

from check_cabinet_derivations import children, initialise_inputs, kept, ordered, tree
import check_fixed_scores as scores
from check_local_gaps import score_moves
from check_stopped_pairs import records
import check_stop_contrasts as contrasts

GUARD = 1.e-5


def bounded(matrix, target, old, count, price):
    """The interval for the restricted gain, subtracting the new line prices.

    Any feasible point gives a lower bound on the gain after a full refit.
    The upper bound here concerns the restricted problem only.
    """
    size = np.linalg.norm(matrix, axis=0)
    nz = size > 0.
    x = np.zeros(len(size))
    if nz.any():
        fit = lsq_linear(matrix[:, nz]/size[nz], target, bounds=(0., size[nz]),
                         method="bvls", tol=1e-13)
        assert fit.success
        x[nz] = np.clip(fit.x/size[nz], 0., 1.)
    r = target - matrix @ x
    direction = matrix.T @ r
    gap = np.maximum(direction, 0.).sum() - direction @ x
    assert -GUARD <= gap <= GUARD
    value = .5*(old.r @ old.r - r @ r) - count*price
    return [value-old.gap, value+max(0., gap)]


def separate(kids, m, fr, parent):
    """One sign partition, normalizing the off-diagonal entries by child sizes."""
    n = m.n
    d = len(kids)
    z = np.array([[float(i in g) for i in range(n)] for g in kids])
    assert np.max(z.sum(0)) == 1 and int(z.sum()) == len(parent)
    w = z - m.gamma*z.mean(1, keepdims=True)
    powers = np.stack([p @ z.T for p in (m.Pt, m.Qt)], axis=-1)*(2./np.sqrt(m.sigma2))
    th = fr.theta.reshape(2, -1)[:, fr.family.index(parent)]
    size = z.sum(1)
    raw = (fr.r.reshape(m.Yt.shape) @ w.T).T @ (powers @ th)
    # An unordered pair contributes both orientations once.
    response = raw+raw.T
    np.fill_diagonal(response, 0.)
    scales = np.sqrt(np.outer(size, size))
    mat = response/scales
    lam, vec = np.linalg.eigh(mat)
    p = scores.entry_cost(m, d)-5e-8*m.N
    row = dict(parent=sorted(parent), d=d, price=p, theta=th.tolist(),
               gap=lam[-1]-lam[-2], smallest=np.min(np.abs(vec[:, -1])),
               lam=lam[-1], trials=[])
    if row["gap"] <= 1e-9 or row["smallest"] <= 1e-9:
        return row
    sign = np.sign(vec[:, -1])
    dual = np.diag(sign * (response @ sign))-response
    assert np.linalg.norm(dual @ sign) < GUARD
    spectrum = np.linalg.eigvalsh(dual)
    cut = .25*(sign @ response @ sign - response.sum())
    row.update(dual=spectrum[:2].tolist(), cut=cut)

    def columns(a):
        flow = np.einsum("tji,j->ti", powers, a)
        return (flow[:, None, :]*(w.T @ a)[None, :, None]).reshape(m.N, 2)

    sides = {}
    for b in (1., -1.):
        select = (sign == b)
        if 2 <= int(select.sum()) < d:
            group = frozenset.union(*(g for g, flag in zip(kids, select) if flag))
            sides[group] = columns(select.astype(float))
    row["sides"] = list(map(sorted, ordered(sides)))
    if not sides:
        return row
    if len(sides) == 2:
        # This change replaces the parent contribution by twice each
        # child's. Its residual derivative can be read from a signed cut.
        old = columns(np.ones(d)) @ th
        new = sum(sides.values()) @ (2.*th)
        change = columns(sign) @ th
        assert np.max(np.abs(change-(new-old))) < 1.e-9
        assert abs(fr.r @ change - fr.r @ old - 2*cut) < GUARD
        row.update(old_term=fr.r @ old, norm2=change @ change,
                   twice=fr.r @ change-.5*(change @ change)-fr.gap,
                   feasible=bool(np.max(th) <= .5))

    oldcols = []
    for g in [parent]+list(kids):
        j = fr.family.index(g)
        oldcols.extend([j, j+len(fr.family)])
    local = fr.x[:, oldcols]
    target = fr.r+local @ fr.theta[oldcols]
    offers = [[g] for g in ordered(sides)]
    if len(sides) == 2:
        offers.append(ordered(sides))
    for lines in offers:
        count = len(lines)
        newcols = np.column_stack([sides[g] for g in lines])
        trial = dict(groups=list(map(sorted, lines)), count=count,
                     fixed=bounded(newcols, fr.r, fr, count, p),
                     trunk=bounded(np.c_[local[:, :2], newcols], fr.r+local[:, :2]@th,
                                   fr, count, p),
                     local=bounded(np.c_[local, newcols], target, fr, count, p))
        assert trial["fixed"][0] <= trial["trunk"][1]+GUARD
        assert trial["trunk"][0] <= trial["local"][1]+GUARD
        row["trials"].append(trial)
    return row

def check_tree(inp, fixed, expected):
    model = inp[0]
    v = frozenset(range(model.n))
    base, fr = scores.fit(*inp, fixed)
    assert abs(base["score"]-expected["raw"]) <= GUARD
    nodes = [separate(kids, model, fr, g) for g, kids in children(fixed, v).items()
             if len(kids) >= 3]
    tests = [(fixed | tree(t["groups"]), t, u["price"]) for u in nodes for t in u["trials"]]
    assert len(tests) == len(set(h for h, t, p in tests))
    if tests:
        scores_new = score_moves(inp, fixed, fr, [h for h, _, _ in tests])
    beta = math.log(model.N)-1.96
    for h, t, price in tests:
        obj, gap, _ = scores_new[h]
        value = base["score"]-obj+t["count"]*(beta-price)
        t.update(full=[value-fr.gap, value+gap])
        assert t["local"][0] <= t["full"][1]+GUARD
        for key in ("fixed", "trunk", "local", "full"):
            lower, upper = t[key]
            assert lower > GUARD or upper < -GUARD
        if t["full"][0] > GUARD:
            assert expected["flag"]
            t.update(kept=kept(h, inp[3], v), n_true=len((h-fixed) & inp[3]))
    return dict(nodes=nodes, flag=expected["flag"], old_kept=kept(fixed, inp[3], v))


def verify(f, xd, xdg, reference):
    inp, scale, *_ = scores.measured(f, None, "passive", None)
    assert scale["obs_sha256"] == reference["digest"]
    v = frozenset(range(f.n))
    done, ids = {}, {}
    result = []
    for arm, tag in ((xd, "XD"), (xdg, "XDG")):
        fixed = scores.check_last(arm, v)[0]
        if fixed not in done:
            earlier = reference["tests"][reference["arms"][tag]["before"]]
            done[fixed] = len(result)
            result.append(check_tree(inp, fixed, earlier))
        ids[tag] = done[fixed]
    return dict(case=reference["case"], digest=reference["digest"], arms=ids, tests=result)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--contrasts", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--progress", type=Path)
    args = parser.parse_args()
    for path in (args.output, args.progress):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    data = json.loads(args.contrasts.read_bytes())
    assert data["script_sha256"] == hashlib.sha256(Path(contrasts.__file__).read_bytes()).hexdigest()
    rows = []
    start = time.perf_counter()
    if args.progress:
        args.progress.touch(exist_ok=False)
    for j, ((f, xd, xdg, _), case) in enumerate(zip(records(), data["cases"], strict=True), 1):
        row = verify(f, xd, xdg, case)
        rows.append(row)
        if args.progress:
            with args.progress.open("a", encoding="utf8") as out:
                print(json.dumps(row, default=lambda v: v.item(), allow_nan=False), file=out)
        print(j, row["case"], len(row["tests"]), round(time.perf_counter()-start, 2), flush=True)
    assert len(rows) == 96
    summary = dict(cases=rows, seconds=time.perf_counter()-start,
                   script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   contrasts_sha256=hashlib.sha256(args.contrasts.read_bytes()).hexdigest())
    with args.output.open("x", encoding="utf8") as out:
        json.dump(summary, out, allow_nan=False, default=lambda v: v.item())


if __name__ == "__main__":
    main()
