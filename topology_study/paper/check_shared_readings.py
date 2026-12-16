"""Which recorded voltage errors can reverse both false line decisions?

From topology_study, after check_common_error.py:
  python -B paper/check_shared_readings.py --data-root ROOT --common FILE --output new.json

An edit sets the hourly random voltage error to zero at the indicated
customer (or PCC) and hour. Use the simulated true voltage and retain
the gain error, original weighting, variance, powers and XD supports.
Recompute squared voltage drops, not just their linear perturbation.
Check all single edits and pairs by bounds and direct fits. This is a
retrospective comparison of fixed supports, with no new estimator run.
"""

from __future__ import annotations

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.optimize import lsq_linear

from check_cabinet_derivations import children, feeder, initialise_inputs, kept, rows, tree, valid
import check_common_error as common
import check_fixed_scores as scores
import check_passive_replication as passive
import check_reference_pruning as pruning
import check_stop_radius as radius

PAD = 1.e-6


def stage(s,arm):
    v = frozenset(range(s.n))
    assert tree(arm["tree"])==s.x
    start = scores.check_last(arm,v)[0]
    rows0 = []
    for t in (start,s.x):
        key = dict(kept=kept(t,s.inp[3],v),legal=valid(t|{s.line}))
        if key["legal"]:
            assert s.line not in t
            parent = min([g for g in t|{v} if s.line<g],key=len)
            d = len(children(t,v)[parent])
            price = 0. if d<=9 else .5*math.log(2**d-d-2)
            a = scores.fit(*s.inp,t)[0]
            b = scores.fit(*s.inp,t|{s.line})[0]
            gain = a["score"]-b["score"]
            assert a["gap"]+b["gap"]<PAD
            key.update(width=d,gain=gain,extra=price,net=gain-price)
        else:
            key["crosses"] = pruning.supports(g for g in t if g&s.line and g-s.line and s.line-g)
        rows0.append(key)
    assert rows0[1]["width"]==8 and abs(rows0[1]["gain"]-s.gain)<PAD
    return rows0


def setup(f,entry,src,line):
    obs,pq,v0,v,base = passive.history(f)
    assert scores.obs_hash(obs)==src["digest"]
    inp,_ = passive.prep(f,obs,pq,v0,v,base)
    x = tree(entry["arms"]["XD"]["tree"])
    z = inp[1][0]
    m = inp[0]
    read = np.column_stack([np.sqrt(obs["V0sq"]),np.sqrt(obs["V0sq"][:,None]-obs["Y"])])
    volt = np.column_stack([v0,v])
    tag = np.r_[base.v0_gain,base.v_gain]
    assert base.v_noise==.0005
    noise = (read/volt-1.-tag[None,:])/base.v_noise
    # Signed change to each voltage square on removal of the hourly error.
    delta = ((volt*(1.+tag[None,:]))**2-read**2)/math.sqrt(m.sigma2)
    n,h = f.n,f.hours
    J = np.column_stack([np.ones(n),-np.eye(n)])
    J -= m.gamma*J.mean(axis=0,keepdims=True)

    def expand(ix):
        raw = np.zeros((h,n+1))
        raw.flat[ix] = delta.flat[ix]
        e = raw@J.T
        return (e-e.mean(axis=0,keepdims=True)).ravel()

    assert np.max(np.abs(expand(np.arange(delta.size))+inp[1][3]+inp[1][4]))<1.e-9
    a,old = scores.fit(*inp,x)
    b,new = scores.fit(*inp,x|{line})
    price = math.log(n*h)-1.96
    gain = a["score"]-b["score"]
    assert abs(gain-src["at_xd"])<PAD
    j = new.family.index(line)
    mat = np.column_stack([old.x[:,old.live],new.x[:,[j,j+len(new.family)]]])
    size = np.linalg.norm(mat,axis=0)
    Q,R = np.linalg.qr(mat/size,mode="reduced")
    assert np.min(abs(np.diag(R)))>1.e-6
    assert np.linalg.norm(Q.T@Q-np.eye(len(R)))<1.e-9
    assert np.linalg.norm(Q@R-mat/size)<1.e-9
    y = Q.T@z
    # The old span uses the first columns. The orthogonal residual outside
    # the enlarged span cancels in all differences. Apply time centring
    # before forming the coordinates of every one-reading edit.
    p = Q.reshape(h,n,-1)
    p = p-p.mean(axis=0,keepdims=True)
    atoms = ((J.T@p)*delta[:,:,None]).reshape(delta.size,-1)
    oldsq = np.einsum("ij,ij->i",atoms[:,:-2],atoms[:,:-2])
    check = [32*(n+1)+51,68*(n+1)+62]
    assert np.linalg.norm(Q.T@expand(check)-atoms[check].sum(axis=0))<1.e-9
    worst = [0.]

    def solve(k,w):
        A = R[:,:k]
        trial = lsq_linear(A,w,bounds=(0.,size[:k]),method="bvls",tol=1.e-13)
        assert trial.success
        theta = np.clip(trial.x,0.,size[:k])
        residual = w-A@theta
        grad = -A.T@residual
        gap = grad@theta-np.minimum(grad,0.)@size[:k]
        assert -1.e-8<gap<PAD
        worst[0] = max(worst[0],gap)
        return .5*(residual@residual),residual

    def net(ids):
        w = y+atoms[list(ids)].sum(axis=0) if len(ids) else y
        a,p = solve(len(size)-2,w)
        b,q = solve(len(size),w)
        return a-b-price,p-q

    assert abs(net([])[0]-gain)<PAD
    oldfit,newfit = radius.refitter(old.x),radius.refitter(new.x)

    def direct(ids):
        w = z+expand(ids)
        a,_,e = oldfit(w)
        b,_,f0 = newfit(w)
        worst[0] = max(worst[0],e,f0)
        return a-b-price

    return SimpleNamespace(n=n,h=h,inp=inp,x=x,line=line,gain=gain,price=price,z=z,old=old,
                           direct=direct,noise=noise,atoms=atoms,oldsq=oldsq,net=net,
                           expand=expand,check=check,worst=worst)

def check_edits(s):
    g,r = s.net([])
    # g(z+a) >= g(z) + <r,a> - ||P_old a||^2/2 - old fit gap.
    # For a pair, charge each reading its full squared projected norm.
    eps = s.inp[0].N*5.e-8
    one = g+s.atoms@r-.5*s.oldsq
    both = one-.5*s.oldsq
    order = np.argsort(both)
    roots = [int(i) for i in order if both[i]<=(g+eps+PAD)/2]
    assert roots and min(one[i] for i in order[len(roots):])>eps+PAD
    gain = {}
    eligible = {}
    for j,i in enumerate(roots):
        p,d = s.net([i])
        assert p>eps+PAD and p>=one[i]-PAD
        gain[i] = p
        # Anchor the second test at the first edited reading.
        rest = order[j+1:]
        screen = np.maximum(p+s.atoms@d-.5*s.oldsq,both[i]+both-g)
        eligible[i] = screen[rest]<=eps+PAD
    weakest = min(gain,key=gain.get)
    for i in order[len(roots):]:
        if one[i]<=gain[weakest]+PAD:
            gain[int(i)] = s.net([i])[0]
            if gain[int(i)]<gain[weakest]:
                weakest = int(i)
    assert abs(s.direct([weakest])-gain[weakest])<PAD and gain[weakest]>eps+PAD
    tests = 0
    yes,band = {},{}
    near = []
    thresholds = (-eps,0.,eps)
    check_distance = math.inf
    tight = (math.inf,None)
    sanity = []
    for j,i in enumerate(roots):
        rest = order[j+1:]
        # Check a rejected companion as well, including the weakest anchor.
        reject = rest[~eligible[i]]
        if len(reject):
            sanity.append((i,int(reject[0])))
        for k in rest[eligible[i]]:
            ids = tuple(sorted([i,int(k)]))
            value = s.net(ids)[0]
            tests += 1
            if abs(value)<tight[0]:
                tight = (abs(value),ids)
            dist = min(abs(value-t) for t in thresholds)
            check_distance = min(dist,check_distance)
            if dist<1.e-4:
                assert abs(value-s.direct(list(ids)))<1.e-7
            if dist<1.e-7:
                near.append((ids,value,s.direct(list(ids))))
            if value<=eps:
                band[ids] = value
            if value<=0.:
                yes[ids] = value
    for ids in sanity:
        assert s.net(ids)[0]>eps
    assert tight[1] and abs(abs(s.direct(list(tight[1])))-tight[0])<PAD
    assert tuple(s.check) in yes
    print("anchors",len(roots),"fits",tests,"failures",len(yes),"near",near,
          "minimum single",gain[weakest],weakest,"closest pair",tight,flush=True)
    summary = dict(readings=len(order),anchors=len(roots),single_fits=len(gain),
                   minimum_single=gain[weakest],weakest=weakest,total=math.comb(len(order),2),
                   checked=tests,audit=len(sanity),reversals=len(yes),near=near,closest=tight)
    summary.update(eps=eps,closest_to_boundary=check_distance,
                   thresholds=[sum(v<=t for v in band.values()) for t in thresholds],
                   sites=sorted({i%(s.n+1)-1 for ids in yes for i in ids}))
    return summary,band


def scan(s):
    """Directly check all possible single additions at this junction."""
    v = frozenset(range(s.n))
    parent = min([g for g in s.x|{v} if s.line<g],key=len)
    kids = children(s.x,v)[parent]
    assert len(kids)==8
    before,after = s.z,s.z+s.expand(s.check)
    fit = radius.refitter(s.old.x)
    a,b = fit(before),fit(after)
    gap = max(a[2],b[2])
    table = {}
    m = s.inp[0]
    for k in range(2,len(kids)):
        for c in combinations(kids,k):
            line = frozenset.union(*c)
            z = np.array([int(i in line) for i in range(s.n)])
            w = z-m.gamma*z.mean()
            added = np.column_stack([(2.*(power@z)[:,None]*w[None,:]).ravel()
                                     for power in (m.Pt,m.Qt)])/math.sqrt(m.sigma2)
            mat = np.column_stack([s.old.x,added])
            refit = radius.refitter(mat)
            u,r = refit(before),refit(after)
            gap = max(gap,u[2],r[2])
            table[line] = (a[0]-u[0]-s.price,b[0]-r[0]-s.price)
    assert len(table)==246 and abs(table[s.line][0]-s.gain)<PAD
    assert abs(table[s.line][1]-s.direct(s.check))<PAD and gap<PAD
    return dict(tested=len(table),old=sum(x[0]>0. for x in table.values()),
                new=sum(x[1]>0. for x in table.values()),
                best=max(x[1] for x in table.values()),
                other=[max(value[j] for key,value in table.items() if key!=s.line)
                       for j in (0,1)],max_gap=gap)

def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("data-root","common","output"):
        parser.add_argument("--"+k,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    earlier = json.loads(args.common.read_bytes())
    assert earlier["script_sha256"]==pruning.sha(common.__file__)
    pair, = [r for r in earlier["cases"] if r["seed"]==83 and r["days"]==8]
    line = frozenset(earlier["line"])
    source = {r["case"]:r for r in pair["records"]}
    entries = {}
    for _,entry in rows("phaseM/xd_8d").items():
        f = feeder(entry)
        key = "eight "+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
        if key in source:
            entries[key] = (f,entry)
    saved = {}
    for f,row,_,_ in scores.eight_day_cases():
        key = "eight "+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
        if key in source:
            saved[key] = row["arms"]["XD"]
    assert set(entries)==set(saved)==set(source) and len(entries)==2
    result,passed = [],[]
    noise = None
    for key,(f,entry) in sorted(entries.items()):
        s = setup(f,entry,source[key],line)
        if noise is not None:
            discrepancy = abs(noise-s.noise).max()
            assert discrepancy<1.e-9
        noise = s.noise
        stages = stage(s,saved[key])
        pairs = [s.direct([i]) for i in s.check]+[s.direct(s.check)]
        all_ids = np.arange(noise.size)
        daily = [s.direct(day) for day in np.split(all_ids,8)]
        last = s.direct(all_ids[144*75:])
        print(key,stages,pairs,"last 48",last,flush=True)
        table,which = check_edits(s)
        assert abs(which[tuple(s.check)]-pairs[-1])<PAD
        node = scan(s)
        print("all unions",node,flush=True)
        result.append(dict(case=key,digest=source[key]["digest"],stages=stages,
                           example=pairs,daily=daily,last=last,metrics=table,
                           node=node,max_gap=s.worst[0]))
        passed.append(which)
    assert result[0]["metrics"]["eps"]==result[1]["metrics"]["eps"]
    eps = result[0]["metrics"]["eps"]
    pairs = {k:max(passed[0][k],passed[1][k]) for k in set(passed[0])&set(passed[1])}
    joint = sorted(k for k,v in pairs.items() if v<=0.)
    assert not any(q["metrics"]["near"]for q in result)
    hits = sorted({i for j in joint for i in j})
    assert tuple(s.check) in joint
    group = lambda j: j%75-1
    earlier_count = sum(j<144*75 for i,j in joint)
    later_count = sum(i>=144*75 for i,j in joint)
    together = dict(count=len(joint),readings=len(hits),meters=sorted({group(i)for i in hits}),
                    same_meter=sum(group(i)==group(j)for i,j in joint),
                    first_six=earlier_count,last_two=later_count,
                    mixed=len(joint)-earlier_count-later_count,
                    inside=sum(group(i) in line and group(j) in line for i,j in joint))
    together.update(thresholds=[sum(v<=t for v in pairs.values()) for t in (-eps,0.,eps)],
                    hourly_range=[min(noise.ravel()[hits]),max(noise.ravel()[hits])],
                    frequent={k:sum(k in t for t in joint) for k in s.check})
    print("joint",together,flush=True)
    report = dict(cases=result,joint=together,pairs=[[k,passed[0][k],passed[1][k]]for k in joint],
                  indices=s.check,example=noise.ravel()[s.check].tolist(),
                  noise_discrepancy=discrepancy,script_sha256=pruning.sha(__file__),
                  common_sha256=pruning.sha(args.common))
    with args.output.open("x",encoding="utf8") as f:
        json.dump(report,f,default=lambda x:x.item(),allow_nan=False)


if __name__=="__main__":
    main()
