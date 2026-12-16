"""Certify the entire path as the voltage discrepancy of meter 61 is restored.

From topology_study, after check_boundary_61.py:
  python -B paper/check_boundary_path.py --data-root ROOT --competitors FILE --boundary FILE --output new.json

Use both endpoints to exclude substitutions on the whole interval.
Compute every change of the minimum over the remaining supports from
the affine intervals of the bounded least-squares fits. Check signs of
the spectral proposal by derivatives, not just a grid of readings.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import check_boundary_61 as bd
from check_cabinet_derivations import initialise_inputs
import check_fixed_scores as scores
from check_local_gaps import score_moves
import check_parent_competitors as comp
import check_reference_pruning as pruning

PAD = 1.e-5
BAND = 1.20
NAMES = ("W","L","U")


def groups(p):
    return [q-(p.x-{p.parent}) for q in (p.w,p.l,p.u)]


def endpoint(p,inp):
    """Every unlisted pair has gain < cut, including the numerical allowance."""
    beta = math.log(inp[0].N)-1.96
    pair = groups(p)
    bases = [p.x-{p.parent},p.x]
    price,fr = scores.fit(*inp,p.x)
    old = price["score"]
    direct = [[scores.fit(*inp,t|g) for g in pair] for t in bases]
    costs = np.array([[a["score"] for a,b in tests] for tests in direct])
    residual = np.array([[b.r for a,b in tests] for tests in direct])
    top = costs.min(1)
    net = old-top
    assert min(net)>BAND+PAD
    assert scores.fit(*inp,bases[0])[0]["score"]>top[0]+BAND+PAD
    # The raw gain with the old parent bounds either kind of net gain.
    single = comp.score_one(inp,p.x,fr,p.kids)["upper"]
    assert single < min(net[0],net[1]+beta)-BAND-PAD
    cut = min(net[0]+beta,net[1]+2*beta)-BAND-PAD
    plans,meta = comp.candidates(inp,p.x,fr,p.kids,cut)
    other = np.full(2,BAND)
    saved = {}
    options = list(plans)
    for j in range(0,len(options),64):
        part = options[j:j+64]
        vals = score_moves(inp,p.x,fr,[t|g for g in part for t in bases])
        for g in part:
            trial = np.array([vals[t|g][0] for t in bases])
            assert all(vals[t|g][1]<PAD for t in bases)
            assert old-trial[1]+2*beta<=plans[g]+PAD
            assert trial[0]+beta>=trial[1]-PAD
            if g in pair:
                assert np.max(abs(trial-costs[:,pair.index(g)]))<PAD
            else:
                other = np.minimum(other,trial-top-PAD)
                if np.min(trial-top)<BAND:
                    saved[g] = trial
    meta.update(single=single,refits=len(plans),distinct_close=len(saved),gap=other.tolist())
    return costs,residual,top,meta,saved


def chords(p,ends,inputs):
    """Uniform separation by lower chords for rivals and feasible upper curves."""
    (c0,r0,b0,_,a0),(c1,r1,b1,_,a1) = ends
    nu = bd.meter(p,61)
    # The common 1/2 ||y(t)||^2 is subtracted throughout.
    bend = .5*(nu@nu-np.sum((r1-r0)**2,axis=2))
    assert np.min(bend)>-PAD
    # Cover [0,1]. Each upper bound maximises a linear term and a
    # quadratic term separately on a whole closed subinterval.
    division = np.arange(1025)/1024
    left,right = division[:-1],division[1:]
    near = np.clip(.5,left,right)
    def separation(d0,d1):
        x = (c0-d0[:,None])[:,:,None]
        y = (c1-d1[:,None])[:,:,None]
        linear = np.maximum(x+(y-x)*left,x+(y-x)*right)
        bump = np.maximum(0.,bend)[:,:,None]*near*(1.-near)
        return (linear+bump).min(1).max(1)
    req = separation(b0,b1)
    margin = BAND-req-PAD
    # A rival close at just one endpoint is checked at both.
    for g in a0.keys()|a1.keys():
        rivals = []
        for inp in inputs:
            rivals.append(np.array([scores.fit(*inp,t|g)[0]["score"]
                                     for t in (p.x-{p.parent},p.x)]))
        margin = np.minimum(margin,-separation(*rivals)-PAD)
    assert np.min(margin)>PAD, (margin,req)
    return dict(advance=req.tolist(),slack=margin.tolist(),bend=bend.tolist(),
                close_either=len(a0.keys()|a1.keys()))


def itinerary(p,g,delta,split=False):
    """Fit all faces of the one-dimensional path. Check KKT at both ends."""
    y = np.stack([p.inp[1][0]-delta,delta],axis=1)
    beta = math.log(p.inp[0].N)-1.96
    anchor,original = scores.fit(*p.inp,g)
    assert np.all(original.live)
    x = original.x/original.l
    gram = x.T@x
    rhs = x.T@y
    pending = [(0.,1.)]
    segments = []
    worst = 0.
    while pending:
        assert len(segments)<500
        start,end = pending.pop()
        c = .5*(start+end)
        trial,fr = scores.fit(*bd.shifted(p.inp,(1.-c)*delta),g)
        assert fr.family==original.family and np.array_equal(fr.x,original.x)
        # BVLS may return a scaled bound at roundoff distance from zero.
        # Use it only to seed the face; recompute the affine solution
        # and recheck its endpoint gradients in physical units below.
        lower,upper = fr.theta*fr.l<1.e-11,(1.-fr.theta)*fr.l<1.e-11
        free = ~(lower|upper)
        # Coefficients in columns 0 and 1 are intercepts and slopes.
        z = np.zeros_like(rhs)
        z[upper,0] = original.l[upper]
        z[free] = np.linalg.solve(gram[free][:,free],(rhs-gram@z)[free])
        gradient = gram@z-rhs
        cap = np.zeros_like(z)
        cap[:,0] = original.l
        constraints = np.vstack([z[free],(cap-z)[free],gradient[lower],-gradient[upper]])
        h,k = constraints.T
        assert min(h+c*k)>-1.e-9
        left = max(start,np.max(-h[k>1.e-13]/k[k>1.e-13],initial=-np.inf))
        right = min(end,np.min(-h[k<-1.e-13]/k[k<-1.e-13],initial=np.inf))
        assert left<c<right
        if left-start<1.e-9:
            left = start
        else:
            pending.append((start,left))
        if end-right<1.e-9:
            right = end
        else:
            pending.append((right,end))
        r = y-x@z
        for t in (left,right):
            eta = z@np.array([1.,t])
            # Independent, physical-column first-order gap at the endpoints.
            theta = np.clip(eta/original.l,0.,1.)
            assert np.max(abs(theta*original.l-eta))<1.e-8
            grad = -fr.x.T@(y[:,0]+t*y[:,1]-fr.x@theta)
            gap = grad@theta-np.minimum(grad,0.).sum()
            assert -1.e-8<gap<PAD
            worst = max(worst,gap)
        cost = np.array([.5*(r[:,0]@r[:,0])+beta*len(g),r[:,0]@r[:,1],.5*(r[:,1]@r[:,1])])
        assert abs(np.polyval(cost[::-1],c)-trial["score"])<1.e-7
        mode = dict(start=left,end=right,cost=cost)
        if split:
            m = len(fr.family)
            j = fr.family.index(p.parent)
            a = (z/original.l[:,None])[[j,m+j]]
            _,w,profile = bd.factors(p)
            flow = np.einsum("ij,itk->jtk",a,profile)
            e = r.T.reshape(2,*p.err.shape)@w.T
            mm = np.zeros((3,len(w),len(w)))
            for i in range(2):
                for j in range(2):
                    b = e[i].T@flow[j]
                    b = b+b.T
                    np.fill_diagonal(b,0.)
                    mm[i+j] += b
            assert np.max(abs(mm[0]+c*mm[1]+c*c*mm[2]-bd.matrix(p,fr)[0]))<1.e-8
            mode["matrix"] = mm
        segments.append(mode)
    segments.sort(key=lambda s:s["start"])
    assert segments[0]["start"]==0. and segments[-1]["end"]==1.
    for a,b in zip(segments,segments[1:]):
        t = a["end"]
        assert t==b["start"]
        assert abs(np.polyval((a["cost"]-b["cost"])[::-1],t))<1.e-7
        if split:
            d = a["matrix"]-b["matrix"]
            assert np.max(abs(d[0]+t*d[1]+t*t*d[2]))<1.e-7
    assert abs(segments[-1]["cost"].sum()-anchor["score"])<1.e-7
    return segments,worst


def piece(paths,t):
    return next(s for s in paths if s["start"]<=t<=s["end"])


def order(p,extra,delta):
    traced = [itinerary(p,g|extra,delta) for g in (p.w,p.l,p.u)]
    fits = [s for s,err in traced]
    knots = sorted({0.}|{r["end"] for path in fits for r in path})
    roots = []
    for a,b in zip(knots,knots[1:]):
        cost = [piece(path,.5*(a+b))["cost"] for path in fits]
        for i in range(3):
            for j in range(i):
                d = cost[i]-cost[j]
                # All differences on this interval are exact quadratics.
                for t in (a,b):
                    assert abs(np.polyval(d[::-1],t))>1.e-6
                for t in np.roots(d[::-1]):
                    if abs(t.imag)<1.e-8 and a<t.real<b:
                        t = float(t.real)
                        assert abs(d[1]+2*t*d[2])>1.e-3
                        assert abs(np.polyval(d[::-1],t))<1.e-8
                        roots.append(t)
    pts = [0.,*sorted(roots),1.]
    assert min(np.diff(pts))>1.e-5
    segments = []
    for a,b in zip(pts,pts[1:]):
        t = .5*(a+b)
        values = [np.polyval(piece(s,t)["cost"][::-1],t) for s in fits]
        assert min(np.diff(sorted(values)))>1.e-5
        new = NAMES[int(np.argmin(values))]
        if not segments or segments[-1][1]!=new:
            segments.append((a,new))
    # Verify each reported crossing independently and store differences for the figure.
    for j,(t,_) in enumerate(segments):
        if not j:
            continue
        for r in (t-1.e-5,t+1.e-5):
            inp = bd.shifted(p.inp,(1.-r)*delta)
            scores0 = [scores.fit(*inp,g|extra)[0]["score"] for g in (p.w,p.l,p.u)]
            assert NAMES[int(np.argmin(scores0))]==segments[j-int(r<t)][1]
            assert np.diff(sorted(scores0))[0]>1.e-6
    grid = np.linspace(0.,1.,11)
    table = [[np.polyval(piece(s,t)["cost"][::-1],t) for s in fits] for t in grid]
    return dict(steps=list(map(len,fits)),max_gap=max(err for _,err in traced),switches=segments,
                crossings=pts[1:-1],gaps=(np.array(table)[:,1:]-np.array(table)[:,:1]).tolist())


def spectral(p,delta):
    path,err = itinerary(p,p.x,delta,split=True)
    stats = []
    def value(t):
        m = piece(path,t)["matrix"]
        return bd.leading(m[0]+t*m[1]+t*t*m[2])[1][p.index]

    def guard(mm,a,b):
        assert b-a>1.e-9
        c,h = .5*(a+b),.5*(b-a)
        m = mm[0]+c*mm[1]+c*c*mm[2]
        slope = mm[1]+2.*c*mm[2]
        speed = np.linalg.norm(slope,2)
        acc = 2.*np.linalg.norm(mm[2],2)
        d,v = np.linalg.eigh(m)
        gap = d[-1]-d[-2]-2*h*(speed+.5*h*acc)
        if gap>0.:
            x = v[:,-1]*np.sign(v[0,-1])
            dx = v[:,:-1]@((v[:,:-1].T@(slope@x))/(d[-1]-d[:-1]))
            lip = (speed+h*acc)/gap
            lower = dx[p.index]-h*(5.*lip**2+acc/gap)
            fixed = np.min(abs(np.delete(x,p.index)))-lip*h
            if lower>1.e-6 and fixed>1.e-6:
                stats.append([lower,fixed,gap])
                return
        guard(mm,a,c)
        guard(mm,c,b)

    for node in path:
        guard(node["matrix"],node["start"],node["end"])
    first,last = value(0.),value(1.)
    switch = None
    if first*last<0.:
        switch = brentq(value,0.,1.,xtol=1.e-13)
        assert abs(value(switch))<1.e-9
        for t in [switch-1.e-5,switch+1.e-5]:
            inp = bd.shifted(p.inp,(1.-t)*delta)
            _,fr = scores.fit(*inp,p.x)
            u = bd.leading(bd.matrix(p,fr)[0])[1]
            assert np.sign(t-switch)==np.sign(u[p.index])
            assert abs(u[p.index]-value(t))<1.e-8
    return dict(steps=len(path),intervals=len(stats),first=first,last=last,root=switch,
                lower=np.min(stats,axis=0).tolist(),max_gap=err,
                values=[value(t) for t in np.linspace(0.,1.,11)])


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","competitors","boundary","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    earlier = json.loads(args.boundary.read_bytes())
    assert earlier["competitors_sha256"]==pruning.sha(args.competitors)
    assert earlier["script_sha256"]==pruning.sha(bd.__file__)
    out = []
    for p,z in zip(bd.inputs(args.competitors),earlier["cases"],strict=True):
        assert p.case==z["case"] and p.proof["digest"]==z["digest"]
        delta = bd.meter(p,61)
        inputs = [bd.shifted(p.inp,delta),p.inp]
        ends = []
        for i,inp in enumerate(inputs):
            ans = endpoint(p,inp)
            print(p.case,i,ans[3],flush=True)
            ends.append(ans)
        bounds = chords(p,ends,inputs)
        print("exclusion",bounds,flush=True)
        item = dict(case=p.case,digest=z["digest"],ends=[s[3] for s in ends],bounds=bounds)
        for label,extra in (("drop",set()),("keep",{p.parent})):
            check = order(p,extra,delta)
            for j,i in ((0,65),(-1,0)):
                old = z["corrections"][i][label]
                assert np.max(abs(np.array(check["gaps"][j])-old[::-1]))<PAD
            print(label,check["switches"],check["steps"],flush=True)
            item[label] = check
        split = spectral(p,delta)
        print("spectral",split,flush=True)
        item["spectral"] = split
        out.append(item)
    data = dict(cases=out,script_sha256=pruning.sha(__file__),boundary_sha256=pruning.sha(args.boundary),
                competitors_sha256=pruning.sha(args.competitors))
    with args.output.open("x",encoding="utf8") as s:
        json.dump(data,s,default=lambda v:v.item(),allow_nan=False)


if __name__ == "__main__":
    main()
