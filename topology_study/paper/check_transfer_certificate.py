"""Certify and independently enumerate the one-parameter parent transfer.

Run from topology_study after check_residual_split.py and check_split_geometry.py:
  python -B paper/check_transfer_certificate.py --data-root ROOT --spectral FILE --geometry FILE --output new.json

The seven matrix inequalities are checked with integer arithmetic on the
represented floating-point moments. This is a conditional certificate for
a specified family of feasible changes, not a bound on unrestricted refits.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import null_space

from check_cabinet_derivations import children, initialise_inputs, tree
import check_fixed_scores as scores
import check_residual_split as residual
import check_split_geometry as geometry
from check_stopped_pairs import records


def integers(mat):
    """Multiply the represented binary rationals by one common power of two."""
    pieces = [[float(x).as_integer_ratio() for x in row] for row in mat]
    scale = max(d for row in pieces for n,d in row)
    a = np.array([[n*(scale//d) for n,d in row] for row in pieces], dtype=object)
    assert all(scale%d == 0 for row in pieces for n,d in row)
    assert np.array_equal(a, a.T)
    return a


def positive(matrix):
    """Strict positivity of every leading principal minor by Bareiss elimination."""
    a = matrix.copy()
    assert a.dtype == object and np.array_equal(a, a.T)
    assert all(isinstance(x, int) for x in a.flat)
    prev = 1
    for k in range(len(a)):
        pivot = a[k,k]
        assert pivot > 0
        if k+1 < len(a):
            sub = pivot*a[k+1:,k+1:]-np.outer(a[k+1:,k], a[k,k+1:])
            assert not np.any(sub%prev)
            a[k+1:,k+1:] = sub//prev
        prev = pivot


def verify_matrices(space, flow, value, s, j):
    d = len(s)
    eye = np.array(np.eye(d, dtype=int).tolist(),dtype=object)
    v = np.array([int(t) for t in s],dtype=object)
    assert np.array_equal(v, s) and all(abs(t)==1 for t in v)
    raw = list(map(integers, (space, flow, value)))
    weights = [v@a@v for a in raw]
    assert min(weights) > 0
    scale = math.prod(weights)
    p, q, m = [a*(scale//b) for a,b in zip(raw,weights,strict=True)]
    assert all(v@a@v == scale for a in (p,q,m))
    positive(p)
    positive(scale*eye-8*p)
    active = np.any(q!=0,axis=0)
    assert active[j] and sum(active)==d-1
    positive((5*q-scale*np.outer(eye[j],eye[j]))[np.ix_(active,active)])
    # Thus x'Qx/x'Px > (1/5)/(d/8) > 1/16 for every sign x.
    assert 16*8 > 5*d

    def balance(a):
        h = d*(a-np.diag(v*(a@v)))+scale*eye
        assert np.trace(h-a*d)==0 and np.array_equal(h@v, scale*v)
        return h

    g,h,l = map(balance,(p,q,m))
    basis = eye[:,:-1].copy()
    basis[-1,:] = -v[-1]*v[:-1]
    assert not np.any(v@basis)
    unit = null_space(s[None,:])
    checks = {}

    def certificate(key, matrix, multiplier):
        # On s-perp prove the eigenvalue exceeds 3/500 exactly.
        factor = d*scale*multiplier
        positive(basis.T@(500*matrix-3*factor*eye)@basis)
        measured = np.asarray(matrix/factor, dtype=float)
        checks[key] = float(np.linalg.eigvalsh(unit.T@measured@unit)[0])
        assert checks[key] > .006

    for u,w in [(1,1),(1,4),(4,4),(4,8),(8,8)]:
        certificate(f"{u/4:g},{w/4:g}", u*w*g+16*h-4*(u+w)*l, 16)
    certificate("slope", 2*g-l, 1)
    certificate("limit", g, 1)
    return checks


def focused(f, xd, spec, split):
    inp, scale, *_ = scores.measured(f, None, "passive", None)
    assert scale["obs_sha256"] == spec["digest"] and f.n==74
    m = inp[0]
    v = frozenset(range(f.n))
    fixed = scores.check_last(xd, v)[0]
    parent = frozenset(xd["trace"]["root_swap"]["taken_out"])
    kids = children(fixed, v)[parent]
    d = len(kids)
    assert d==16
    _, fr = scores.fit(*inp, fixed)
    z = np.array([[float(i in g) for i in range(m.n)] for g in kids])
    w = z-m.gamma*z.mean(1, keepdims=True)
    th = fr.theta.reshape(2, -1)[:, fr.family.index(parent)]
    power = (m.Pt*th[0]+m.Qt*th[1])@z.T*(2./np.sqrt(m.sigma2))
    right = (fr.r.reshape(m.Yt.shape)@w.T).T@power
    value = .5*(right+right.T)
    space = w@w.T
    flow = power.T@power
    size = z.sum(1)
    raw = 2*value.copy()
    np.fill_diagonal(raw, 0.)
    eigen = np.linalg.eigh(raw/np.sqrt(np.outer(size,size)))[1][:,-1]
    s = np.sign(eigen)*np.sign(eigen[0])
    details, = [u for u in spec["tests"][spec["arms"]["XD"]]["nodes"] if u["parent"]==sorted(parent)]
    sides = frozenset(frozenset.union(*(g for g,a in zip(kids,s) if a==b)) for b in (-1.,1.))
    assert sides == tree(details["sides"]) and np.array_equal(s,split["signs"])
    assert details["feasible"] and th.max() <= .5
    alpha, omega, linear = [float(s@k@s) for k in (space,flow,value)]
    assert abs(linear-details["old_term"]-2.*details["cut"]) < 1.e-7
    assert abs(alpha*omega-details["norm2"]) < 1.e-7
    # Locate a coordinate with a large independent flow component.
    diag = np.diag(np.linalg.pinv(flow/omega))
    j = int(np.argmin(np.where(diag>1.e-8,diag,np.inf)))
    checks = verify_matrices(space, flow, value, s, j)
    step = linear/(alpha*omega)
    assert 0. < step < 1.
    best = .5*linear*step
    assert best-fr.gap > 2*details["price"]
    assert abs(linear-.5*alpha*omega-fr.gap-split["gain"]) < 1.e-6

    # Independent enumeration, signs identified up to reversal.
    ids = np.arange(1 << (d-1))
    labels = 1.-2.*((ids[:,None] & (1 << np.arange(d)))>0.)
    left = (labels>0.).sum(1)
    valid = (left>=2)&(left<=d-2)
    assert valid.sum() == (1 << (d-1))-d-1

    def diagprod(g):
        return np.sum((labels@g)*labels,axis=1)
    norms = np.sqrt(diagprod(space)*diagprod(flow))
    assert norms.min()>0.
    slopes = diagprod(value)
    steps = np.clip(slopes/norms**2,0.,1.)
    gains = steps*slopes-.5*(steps*norms)**2
    winner = int(np.argmax(gains))
    assert abs(gains[winner]-best)<1.e-8 and valid[winner]
    assert np.array_equal(labels[winner]*labels[winner,0],s)
    order = np.argsort(-gains)
    rest = valid.copy()
    rest[winner] = False
    assert gains[winner] > gains[order[1]]+1.e-6 and valid[order[1]]
    assert min(abs(gains[valid]-2*details["price"])) > 1.e-5
    # Exact distance to a different best direction if r changes and all
    # directions are frozen. Verify that the step cap is slack at the tie.
    dot = (labels@space@s)*(labels@flow@s)/norms/math.sqrt(alpha*omega)
    assert np.max(dot[rest])<1.-1.e-8
    response = slopes/norms
    dist = np.full(len(ids),np.inf)
    dist[rest] = (response[winner]-response[rest])/np.sqrt(2.-2.*dot[rest])
    tie = int(np.argmin(dist))
    tied = .5*(response[winner]+response[tie])
    # A saturated winner would score at least half its squared length.
    # No competitor can attain that value anywhere in this ball.
    cap_exclusion = norms[winner]-max(response[rest])
    assert 0. < dist[tie] < min(cap_exclusion, response[winner])
    assert 0.<tied<min(norms[winner],norms[tie])
    def changed(i):
        t = labels[i]
        sign = 1. if t@s >= 0. else -1.
        return [min(g) for g,a,b in zip(kids,t,s,strict=True) if a!=b*sign]
    return dict(checks=checks, flow_index=min(kids[j]), space=alpha, flow=omega,
                derivative=linear, step=step, gain=best, price=2*details["price"], gap=fr.gap,
                second=gains[order[1]], changed=changed(order[1]), eligible=int(sum(valid)),
                paying=int(sum(gains[valid]>2*details["price"])),
                direction_tie=dist[tie], tie_changed=changed(tie), tie_response=tied,
                before_cap=norms[winner]-response[winner], cap_exclusion=cap_exclusion,
                positive_margin=response[winner]-math.sqrt(4.*details["price"]+2.*fr.gap))


def archive(prior):
    """Best scalar transfer per state with adaptive step or unit step."""
    results = []
    for record in prior["cases"]:
        for name,index in record["arms"].items():
            state = record["tests"][index]
            trials = []
            for node in state["nodes"]:
                if not node.get("feasible"):
                    continue
                linear = node["old_term"]+2*node["cut"]
                step = max(0.,min(1.,linear/node["norm2"]))
                lower = node["twice"]+.5*(1.-step)*(node["norm2"]*(1.+step)-2.*linear)
                price = 2*node["price"]
                assert abs(lower-price)>1.e-5 and abs(node["twice"]-price)>1.e-5
                assert lower>=node["twice"]-1.e-6
                if lower>price:
                    assert state["flag"]
                trials.append(dict(scaled=lower-price, fixed=node["twice"]-price, step=step, d=node["d"]))
            results.append(dict(case=record["case"], arm=name, expected=state["flag"], trials=trials))
    return results


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("data-root", "output", "spectral", "geometry"):
        parser.add_argument("--"+arg, type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    prior = json.loads(args.spectral.read_bytes())
    geo = json.loads(args.geometry.read_bytes())
    assert sha(residual.__file__) == prior["script_sha256"]
    assert sha(geometry.__file__) == geo["script_sha256"]
    assert sha(args.spectral) == geo["spectral_sha256"]
    (f, xd, _, _), = [c for c in records()
                      if c[0].hours == 192 and "M2p_1" in c[0].name and c[0].seed==81]
    record, = [r for r in prior["cases"] if r["case"]=="eight M2p_1 s81"]
    result = focused(f, xd, record, geo["measured"])
    print(result)
    states = archive(prior)
    assert len(states)==192
    for mode in ("fixed","scaled"):
        print(mode,sum(any(t[mode]>0 for t in s["trials"])for s in states))
    summary = dict(measured=result, states=states, script_sha256=sha(__file__),
                   spectral_sha256=sha(args.spectral), geometry_sha256=sha(args.geometry))
    with args.output.open("x",encoding="utf8") as stream:
        json.dump(summary, stream, default=lambda a:a.item(), allow_nan=False)


if __name__ == "__main__":
    main()
