"""Verify the bound for simultaneous disjoint insertions and the measured violation.

From topology_study, after check_stopped_pairs.py:
  python -B paper/check_joint_ceiling.py --data-root ROOT --stops STOPS --output new.json

The distribution-free calculation is conditional on the stated design.
For the recorded 16 children we use measured powers directly and check
bounded scores separately. These calculations do not run identification.
"""

from __future__ import annotations

import argparse
from fractions import Fraction as Q
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

from check_cabinet_derivations import THETA, children, initialise_inputs, ordered
from check_fixed_scores import check_last, fit, measured
from check_insertion_envelopes import GUARD, adverse_input, sets_of
from check_root_replacements import support


def test_sizes():
    """Compare the comparison matrix with the claimed factor on small partitions."""
    tests = exact = 0
    for sizes in itertools.product(range(1, 4), repeat=4):
        for r in range(2, 6):
            groups = tuple((sizes[j % 4],sizes[(j+1) % 4]) + (1,)*j for j in range(r))
            d = sum(map(len, groups))
            n = sum(map(sum, groups))
            for e in [Q(-1,n+1), Q(0), Q(1,n), Q(1,2), Q(10)]:
                def g(s):
                    return Q(s*s)/(1+e*s)
                all_t = g(n)-sum(g(w) for a in groups for w in a)
                mass = [(g(sum(a))-sum(g(w) for w in a))/all_t for a in groups]
                x = [float(u) for u in mass]
                m = np.array(x)
                k = np.diag(m)-np.outer(m,m)
                length = np.sqrt(np.diag(k))
                corr = k/np.outer(length,length)
                a = np.linalg.solve(corr, np.ones(r))
                assert np.min(a)>0.
                formula = r-m.sum()+np.sqrt(m*(1.-m)).sum()**2/(1.-m.sum())
                assert abs(a.sum()-formula) < 1.e-9
                if e <= 0:
                    assert formula < r+1-2./(d-2*r+4)+1.e-9
                if r == 2:
                    chi = max(e,0)*n
                    limit = 2+(d-2)*(1+chi)/(d+chi)
                    assert formula <= limit+1.e-9
                tests += 1
    # Equal halves are exact. Check by rational arithmetic without any eigenvalues.
    for half in range(2,41):
        d = 2*half
        for w in (1,3,7):
            for e in (Q(0),Q(1,d*d),Q(1,d),Q(1,8),Q(2)):
                chi = e*w*d
                p = Q(half*(half-1),d*(d-1))*(1+chi)/(1+chi/2)
                assert 2*(1-p)/(1-2*p)==2+(d-2)*(1+chi)/(d+chi)
                exact += 1
    return dict(matrix_tests=tests, sharp_equalities=exact)


def proposals(model, g):
    z = np.zeros(model.n)
    z[list(g)] = 1.
    w = z-model.gamma*z.mean()
    u = np.stack([m@z for m in (model.Pt,model.Qt)], axis=1)
    return np.einsum("tk,i->tik",u*math.sqrt(2./model.sigma2),w).reshape(model.N,2)


def all_singles(model, base, q, residual, kids):
    # Build all two-child columns from the physical voltage equation.
    d = len(kids)
    assert d == 16 and set(kids)<=set(base.family)
    i,j = np.triu_indices(d,1)
    edges = (1<<i)+(1<<j)
    b = np.column_stack([proposals(model,kids[u]|kids[v]) for u,v in zip(i,j)])
    b -= q@(q.T@b)
    gram = b.T@b
    prod = b.T@residual
    table = np.zeros((1<<d,5))
    table[edges,:2] = prod.reshape(-1,2)
    mask = (edges[:,None] | edges).ravel()
    for t, (u,v) in enumerate(((0,0),(0,1),(1,1)),2):
        np.add.at(table[:,t],mask,gram[u::2,v::2].ravel())
    for j in range(d):
        y = table.reshape(-1,2,1<<j,5)
        y[:,1] += y[:,0]
    ids = np.arange(1<<d)
    ids = ids[(np.bitwise_count(ids)>1)&(ids < (1<<d)-1)]
    h,k,r,s,t = table[ids].T
    det = r*t-s*s
    assert np.all(r>0) and np.all(t>0) and np.min(det/(r*t))>1.e-10
    a,b = (h*t-k*s)/det,(k*r-h*s)/det
    axes = np.maximum(np.maximum(h,0.)**2/r,np.maximum(k,0.)**2/t)
    score = np.where((a>=0.)&(b>=0.), h*a+k*b, axes)
    top = int(np.argmax(score))
    winner = sets_of(kids, [ids[top]])[0]
    return dict(count=len(ids), best=score[top], next=np.partition(score,-2)[-2], line=sorted(winner))


def cone(x,b):
    scale = np.linalg.norm(x,axis=0)
    z = nnls(x/scale,b)[0]/scale
    h = x@z
    assert np.max(x.T@(b-h)/scale) < 1.e-8
    assert abs(h@(b-h))<1.e-8
    return h@h,z


def geom(u,v):
    a,b = np.linalg.norm(u),np.linalg.norm(v)
    return dict(norm=[a,b], cosine=(u@v)/(a*b), ratio=max(a,b)/min(a,b))


def check_node(inp, fixed, x, a, d, exact):
    model = inp[0]
    v = frozenset(range(model.n))
    kids = children(fixed,v)[x]
    assert len(kids)==16 and a|d==x and not a&d
    base,fr = fit(*inp,fixed)

    def project(g):
        return np.linalg.qr(g.x[:,g.live]/g.l, mode="reduced")[0]

    q = project(fr)
    q0 = project(fit(*inp,fixed-{x})[1])
    y = inp[1][0]
    residual = (y-q@(q.T@y))/math.sqrt(2.)

    def residualise(z,m=q):
        c = proposals(model,z)
        return c-m@(m.T@c)

    A,B = residualise(a),residualise(d)
    first = all_singles(model,fr,q,residual,kids)
    guess = frozenset(first["line"])
    assert abs(cone(residualise(guess),residual)[0]-first["best"]) < 1.e-6
    assert first["best"]>first["next"]+GUARD
    ga,_ = cone(A,residual)
    gb,_ = cone(B,residual)
    both,t = cone(np.column_stack((A,B)),residual)
    u,w = A@t[:2], B@t[2:]
    pos = geom(u,w)
    corr = -pos["cosine"]
    bound = (ga+gb+2*corr*math.sqrt(ga*gb))/(1-corr*corr)
    required = (math.sqrt((both-ga)*(both-gb))-math.sqrt(ga*gb))/both
    assert 0 < required < corr < 1 and both < bound
    assert both > ga+gb+max(ga,gb)
    z = residualise(x,q0)
    h = np.linalg.qr(z,mode="reduced")[0]
    entry = dict()
    for tag, (left,right) in [("fitted",(t[:2],t[2:])), ("common",(THETA,THETA))]:
        p,s = residualise(a,q0)@left, residualise(d,q0)@right
        pl,sl = h.T@p, h.T@s
        assert np.linalg.norm(p-h@pl-A@left) < 1.e-7
        assert np.linalg.norm(s-h@sl-B@right) < 1.e-7
        entry[tag] = dict(before=geom(p,s), after=geom(A@left,B@right),
                          removed=[pl@pl, sl@sl, pl@sl], dot=p@s)
    free = residual@residual
    old_loss = base["score"]-base["parts"]["charge"]
    price = math.log(model.N)-1.96
    bounded = {}
    for tag, groups, amount in [("small",{a},ga), ("large",{d},gb), ("joint",{a,d},both)]:
        rec = fit(*inp,fixed|groups)[0]
        cost = rec["score"]-rec["parts"]["charge"]
        assert cost >= free-amount-GUARD
        bounded[tag] = dict(gain=old_loss-cost, extra=cost-(free-amount), gap=rec["gap"])
    assert abs(bounded["joint"]["gain"]-exact["lower"]) < GUARD
    assert abs(bounded["joint"]["gain"]-(both+old_loss-free-bounded["joint"]["extra"])) < GUARD
    assert abs(price*len(fixed)-base["parts"]["charge"])<GUARD
    return dict(parts=[sorted(a), sorted(d)], point=pos, cos_needed=required,
                free=[ga,gb,both], joint_coeff=t.tolist(), first=first,
                bound=bound, before_after=entry, base_extra=old_loss-free, bounded=bounded)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root", type=Path, required=True)
    p.add_argument("--stops", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    tests = test_sizes()
    f,row,_,_ = adverse_input()
    fixed = check_last(row["arms"]["XD"], frozenset(range(f.n)))[0]
    inp,meta,*_ = measured(f,None,"passive",None)
    stops = json.loads(args.stops.read_bytes())
    case, = [r for r in stops["cases"] if r["hours"] == f.hours and r["name"] == f.name]
    assert meta["obs_sha256"] == case["digest"]
    junction, = [p for p in case["tests"]["XD"]["nodes"] if "leader" in p]
    x = frozenset(junction["parent"])
    best = junction["surviving"][0]
    a, d = ordered(support(best))
    summary = check_node(inp,fixed,x,a,d,best)
    print(tests, summary["free"], summary["first"]["best"], summary["cos_needed"], summary["point"])
    report = dict(tests=tests, measured=summary, script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  stops_sha256=hashlib.sha256(args.stops.read_bytes()).hexdigest())
    with args.output.open("x", encoding="utf8") as out:
        json.dump(report,out,allow_nan=False,default=lambda s:s.item())


if __name__ == "__main__":
    main()
