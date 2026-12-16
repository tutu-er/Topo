"""A repeated insertion of the same false 14-meter group.

After check_retain_parent.py, from topology_study:
  python -B paper/check_common_error.py --data-root ROOT --retain FILE --output new.json

Compare two fixed supports. Retain measured powers, weights and noise
scale. Read only the recorded development configurations. Work in
transformed, standardised squared-voltage units. A common perturbation
in these units need not be identical in raw voltage units.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.optimize import lsq_linear

from check_cabinet_derivations import children,feeder,initialise_inputs,rows,tree,valid
import check_fixed_scores as scores
import check_passive_replication as passive
import check_reference_pruning as pruning
import check_retain_parent as retain

PAD = 1.e-5


def score(frame,signal):
    # Solve on the original column span and check the box gap
    # against the original prediction including its orthogonal residual.
    a = np.sqrt(frame.d)[:,None]*frame.v.T
    x = frame.x[:,frame.live]/frame.l
    b = (frame.v.T@(x.T@signal))/np.sqrt(frame.d)
    trial = lsq_linear(a,b,bounds=(0.,frame.l),method="bvls",tol=1.e-13)
    assert trial.success
    theta = np.zeros(len(frame.theta))
    theta[frame.live] = np.clip(trial.x/frame.l,0.,1.)
    r = signal-frame.x@theta
    g = -frame.x.T@r
    gap = g@theta-np.minimum(g,0.).sum()
    assert -1.e-8<gap<1.e-6
    return .5*(r@r),max(0.,gap)


def gain(s,y):
    a,c = score(s.old,y)
    b,d = score(s.new,y)
    s.gap = max(s.gap,c+d)
    return a-b-s.price


def setup(inp,x,line):
    m = inp[0]
    y = inp[3]
    assert line not in y and valid(y|{line})
    actual,mu,errors,block,day = inp[1]
    a,old = scores.fit(*inp,y)
    b,new = scores.fit(*inp,y|{line})
    cols = new.x[:,[new.family.index(line),new.family.index(line)+len(new.family)]]
    q,_ = np.linalg.qr(old.x[:,old.live]/old.l,mode="reduced")
    delta = cols-q@(q.T@cols)
    assert np.linalg.matrix_rank(delta)==2
    u,_ = np.linalg.qr(delta,mode="reduced")
    assert np.linalg.norm(u.T@mu)<1.e-7
    beta = math.log(m.N)-1.96
    g = a["score"]-b["score"]
    box = a["parts"]["box"]-b["parts"]["box"]
    components = .5*(errors@u)@(u.T@actual)
    assert abs(sum(components)+box-beta-g)<PAD
    proj = u@(u.T@errors[2])
    fraction = np.linalg.norm(proj)
    assert fraction>1.e-6
    data = dict(score=g,components=components.tolist(),box=box,price=beta,
                contribution=.5*fraction**2,
                impedance=new.theta.reshape(2,-1)[:,new.family.index(line)].tolist())
    s = SimpleNamespace(old=old,new=new,gap=0.,mu=mu,y=actual,noise=errors[2],
                        basis=u,unit=proj/fraction,price=beta,info=data)
    assert abs(gain(s,actual)-g)<PAD and abs(gain(s,mu)+beta)<PAD
    data.update(voltage_only=gain(s,mu+errors[2]),no_voltage=gain(s,actual-errors[2]),
                no_hourly=gain(s,actual-block-day))
    if valid(x|{line}) and line not in x:
        data["at_xd"] = scores.fit(*inp,x)[0]["score"]-scores.fit(*inp,x|{line})[0]["score"]
    return s


def compare(samples):
    a,b = samples
    assert a.price==b.price
    mat = a.basis.T@b.basis
    x,c,y = np.linalg.svd(mat)
    # Orient the leading pair to favour a nonnegative increment of the
    # reactive coefficient in the first case (independent of voltage errors).
    left,right = a.basis@x[:,0],b.basis@y[0]
    group = tuple(set(a.new.family)-set(a.old.family))
    j = a.new.family.index(group[0])
    inc = np.linalg.solve(a.basis.T@a.new.x[:,[j,j+len(a.new.family)]],a.basis.T@left)
    direction = (left+right)*np.sign(inc[1])
    direction /= np.linalg.norm(direction)
    free = math.sqrt(4.*a.price/(1.+c[0]))
    necessary = math.sqrt(2.*a.price)
    for z in samples:
        assert abs(.5*np.linalg.norm(z.basis.T@(free*direction))**2-a.price)<1.e-7
    # A second direction is chosen retrospectively using both voltage errors.
    common = a.unit+b.unit
    common /= np.linalg.norm(common)
    amplitude = .5*sum(z.noise@common for z in samples)
    cosine = a.unit@b.unit
    response = .25*amplitude**2*(1.+cosine)
    for z in samples:
        signal = amplitude*common
        assert .5*np.linalg.norm(z.basis.T@signal)**2>response-PAD
        z.info.update(bisector=gain(z,z.mu+signal),removed=gain(z,z.y-signal),
                      fraction=(z.noise@common)**2/(z.noise@z.noise),
                      standardised_projection=z.noise@direction,
                      principal_only=gain(z,z.mu+(z.noise@direction)*direction),
                      price_radius=gain(z,z.mu+free*direction),max_gap=z.gap)
    return dict(principal=c.tolist(),free_radius=free,necessary=necessary,cosine=cosine,
                amplitude=amplitude,lower=response,voltage_cosine=(a.noise@b.noise)/
                (np.linalg.norm(a.noise)*np.linalg.norm(b.noise)))


def bounds(pair,summary):
    # Bisection only seeks a feasible common witness. No monotonicity
    # or optimality of this direction for the bounded fit is assumed.
    a,b = pair
    x,c,y = np.linalg.svd(a.basis.T@b.basis)
    left,right = a.basis@x[:,0],b.basis@y[0]
    u = left+right
    u /= np.linalg.norm(u)
    best = None
    for sign in (-1.,1.):
        v = u*sign
        def check(t):
            return [gain(z,z.mu+t*v) for z in pair]
        lo = summary["necessary"]
        hi = 1.05*summary["free_radius"]
        if min(check(hi))<PAD:
            continue
        for _ in range(18):
            mid = (lo+hi)/2
            if min(check(mid))>PAD:
                hi = mid
            else:
                lo = mid
        test = math.ceil(hi*1000.)/1000.
        g = check(test)
        assert min(g)>PAD
        if best is None or test<best[0]:
            best = (test,g)
    assert best is not None
    summary.update(box_upper=best[0],box_gain=best[1])
    for s in pair:
        s.info.update(max_gap=s.gap)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("data-root","retain","output"):
        parser.add_argument("--"+k,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    prev = json.loads(args.retain.read_bytes())
    assert prev["script_sha256"]==pruning.sha(retain.__file__)
    ix = {r["case"]:r for r in prev["cases"]}
    harm = [r for r in prev["cases"] if r["leader"]["1"] and r["leader"]["1"]["kept"]<r["kept"]]
    assert {r["case"] for r in harm}=={"eight A2p_1 s83","eight M2p_1 s83"}
    chosen = [t["leader"]["1"]["groups"][0] for t in harm]
    assert chosen[0]==chosen[1] and len(chosen[0])==14
    line = frozenset(chosen[0])
    out = []
    for days in (6,8):
        entries = {}
        for _,entry in rows(f"phaseM/xd_{days}d").items():
            f = feeder(entry)
            name = f.label.removeprefix("edp_dev_")
            if name in ("A2p_1","M2p_1"):
                entries[f.seed,name] = (f,entry)
        for seed in range(81,87):
            items = []
            obs_pair = []
            for name in ("A2p_1","M2p_1"):
                f,entry = entries[seed,name]
                key = ("eight " if days==8 else "")+name+f" s{seed}"
                obs,*detail = passive.history(f)
                assert scores.obs_hash(obs)==ix[key]["digest"]
                inp,_ = passive.prep(f,obs,*detail)
                x = tree(entry["arms"]["XD"]["tree"])
                w = frozenset(range(f.n))
                in_parent = [g for g in inp[3] if line<g]
                assert len(in_parent)==1
                kids = children(inp[3],w)[in_parent[0]]
                assert len(kids)==8 and sum(a<=line for a in kids)==4
                item = setup(inp,x,line)
                if days==8 and seed==83:
                    assert abs(item.info["at_xd"]-ix[key]["leader"]["1"]["gain"])<PAD
                item.info.update(case=key,digest=ix[key]["digest"])
                items.append(item)
                obs_pair.append(obs)
            result = compare(items)
            if seed==83:
                bounds(items,result)
            result.update(days=days,seed=seed,records=[s.info for s in items],
                          same_q=np.array_equal(obs_pair[0]["Q"],obs_pair[1]["Q"]))
            out.append(result)
            print(days,seed,"gain",[round(s.info["score"],3) for s in items],
                  "cosine",round(result["voltage_cosine"],6),result.get("box_upper"),flush=True)
    assert len(out)==12
    results = dict(cases=out,line=chosen[0],script_sha256=pruning.sha(__file__),
                   retain_sha256=pruning.sha(args.retain))
    with args.output.open("x",encoding="utf8") as f:
        json.dump(results,f,default=lambda x:x.item(),allow_nan=False)


if __name__ == "__main__":
    main()
