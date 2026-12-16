"""All 96 fixed VAL0 day ends and their matched passive inputs.

From topology_study in a checkout with experiment commit 956ac22d:
  python -B paper/check_val0_decisions.py --data-root ROOT --output new.json
The JSON/JSONL sources come from git show, without checkout or import of
experiment code. Only Phase O and P development data on 81--86 are used.
No order, search, parameter selection or estimation policy is run here.
For each recorded decision compare the returned trees, the reference and
all compatible subsets of the disputed lines with the common lines fixed.
"""

from __future__ import annotations

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
import subprocess
import time

import numpy as np

from check_cabinet_derivations import (
    cabinets, coefficients, delivered, feeder, initialise_inputs, kept, ns, ordered, physics, power, tree, valid,
)
import check_fixed_scores as scores
import check_passive_replication as passive
import check_reference_pruning as pruning

PAD = 1.e-5
REC = "956ac22d56d2f6c2ce6c594015cb3e2f3417c29a"


def read(file):
    path = f"topology_study/experiments/node_miqp/{file}"
    raw = subprocess.check_output(["git","show",REC+":"+path])
    if file.endswith(".jsonl"):
        items = [json.loads(t) for t in raw.splitlines() if t.strip()]
        def key(u):
            return u["feeder"] if isinstance(u["feeder"],str) else u["feeder"]["name"]

        data = {key(r):r for r in items}
        assert len(data)==len(items)
        return data
    return json.loads(raw)


def inputs():
    def merged(old,new):
        r = read("phaseO/o_"+old+"_s81.jsonl")|read("phaseO/o_"+old+"_s8283.jsonl")
        other = read("phaseP/p_"+new+"_s8486.jsonl")
        assert len(r)==len(other)==48 and not set(r)&set(other)
        return r|other
    refs = read("phaseP/rules_s8183.json")|read("phaseP/rules_s8486.json")
    six = merged("6d_XD","6d_dev")
    chosen = merged("x5_VAS","x5_VAS")
    xd = merged("x5_XD","x5_XD")
    assert len(refs)==96 and set(six)==set(refs)==set(chosen)==set(xd)
    return refs,six,chosen,xd


def measures(t,y,v):
    groups = cabinets(y)
    path_errors = set().union(*(t^y))
    cab = set().union(*groups)
    assert valid(t) and all(1<len(g)<len(v) for g in t)
    return dict(n=len(v),kept=kept(t,y,v),right=len(v-path_errors),
                rb=len(cab-path_errors),nb=len(cab),cabs=len(t&groups),ncab=len(groups),
                true=len(t&y),false=len(t-y),exact=int(t==y))


def units():
    refs,six,chosen,xd = inputs()
    for key,r in sorted(refs.items()):
        f = feeder(six[key])
        y = tree(f.truth()[0])
        v = frozenset(range(f.n))
        assert y and cabinets(y)==tree(f.root_lines())
        day,other = [w[key]["splits"]["1"]["days"][0] for w in (chosen,xd)]
        own = six[key]["arms"]["VA" if f.seed<=83 else "VAS"]
        baseline = six[key]["arms"]["XD"]
        ts = {k:tree(t) for k,t in r["trees"].items()}
        assert ts["L0"]==ts["L"] and not r["polish_L"] and not r["load"]
        ts.update({k:ts[w]for k,w in r["final"].items()})
        assert ts["VAS"]==tree(day["tree"]) and ts["VAL"]==ts["A"]
        ts.update(X=tree(other["tree"]),P=tree(own["tree"]),XP=tree(baseline["tree"]),
                  S=tree(chosen[key]["splits"]["1"]["start"]["tree"]),Y=y)
        info = {k:measures(t,y,v) for k,t in ts.items()}
        for k in r["meas"]:
            assert info[k]==r["meas"][k],(key,k,info[k],r["meas"][k])
        name = f.label.removeprefix("edp_dev_")+f" s{f.seed}"
        yield name,r,f,v,ts,info,day,chosen[key]["splits"]["1"]


def ordered_input(f,split):
    """Reconstruct exactly the recorded deliveries with their hourly power-flow blocks."""
    assert f.pool=="dev" and 81<=f.seed<=86 and not f.hidden and f.hours==144
    sim = ns.Simulator(f)
    p,q = delivered(f,sim.p,sim.q,split)
    volts,source = [],[]
    for at,width in [(0,120)]+[(j,1) for j in range(120,144)]:
        t = slice(4*at,4*(at+width))
        order,a,b,_ = physics.power_flow(sim.net,sim.labels,p[t],q[t],sim.v0[t])
        volts.append(a[:,[order.index(i) for i in sim.labels]])
        source.append(b)
    p,q,v0,v,s = (physics.hourly(a[:576]) for a in
                  (p,q,sim.v0,np.concatenate(volts),np.concatenate(source)))
    obs = sim.meters.read(0,p,q,v,v0,s)
    assert all(np.array_equal(obs[k],a) for k,a in zip(("P","Q"),power(f,split),strict=True))
    return obs,(p,q),v0,v,sim.meters.base


def rotated_scale(obs):
    """Remove every within-power null direction, not just zero columns.

    Rotate P and Q separately. A coefficient with both singular directions
    inactive is in the kernel. Check the remaining rank via the angle in
    the appendix, here using the two different right singular bases.
    """
    from scipy.sparse.linalg import LinearOperator, lsmr

    def centre(a):
        return a-a.mean(0)

    x = np.stack([centre(obs[k]) for k in ("P","Q")])
    _,t,n = x.shape
    gamma = scores.gls_gamma(obs["V0sq"],obs["Y"])
    assert t>n and 0<=gamma<1
    u,s,vt = np.linalg.svd(x,full_matrices=False)
    use = s>1.e-12*s.max()
    assert s[use].min()/s.max()>1.e-7
    # Symmetric matrices supported in each inactive space are unobservable.
    missing = (~use).sum(1)
    remainder = float(np.linalg.norm(x-(u*(s*use)[:,None,:])@vt,axis=(1,2)).max())
    s = s*use
    unit = np.concatenate([u[0],u[1]],axis=1)
    sub = unit[:,use.ravel()]
    _,sv,rt = np.linalg.svd(sub,full_matrices=True)
    k = min(t-1,sub.shape[1])
    assert sv[k-1]>1.e-7 and np.max(sv[k:],initial=0.)<1.e-12
    dim = sub.shape[1]-k
    null = np.zeros((2*n,dim))
    null[use.ravel()] = rt[k:].T
    ii,jj = np.triu_indices(n)
    i,j = np.tile(ii,2),np.tile(jj,2)
    block = np.repeat([0,1],len(ii))
    d = np.sqrt(s[block,i]**2+(i!=j)*s[block,j]**2)
    i,j,block,d = (v[d>0] for v in (i,j,block,d))
    rank = len(d)
    assert rank==n*(n+1)-sum(m*(m+1)//2 for m in missing)
    angle = 0.
    if dim:
        def terms(a,b,coef):
            v = null[block*n+a,:]*(s[block,a]*coef/d)[:,None]
            return v[:,:,None]*vt[block,b,None,:]
        table = (terms(i,j,1.)+terms(j,i,i!=j)).reshape(rank,n*dim)
        angle = float(np.linalg.eigvalsh(table.T@table)[-1])
        assert angle<1.-1.e-9
    lower = sv[k-1]*(1.-gamma)*math.sqrt(1.-angle)
    # A rotation is isometric in Frobenius coordinates. The two conversions
    # to a plain upper triangle cost at most sqrt(2) each.
    lo,hi = lower*d.min()/math.sqrt(2),math.sqrt(2)*sv[0]*d.max()
    perturb = 2.*remainder
    assert (lo-perturb)/(hi+perturb)>1.e-10 and perturb/((1-gamma)*s.max()/math.sqrt(2)-perturb)<1.e-10

    def weight(a):
        return a-gamma*a.mean(1,keepdims=True)

    y = centre(weight(obs["Y"])).ravel()
    def apply(c):
        coef = np.zeros((2,n,n))
        coef[block,i,j] = coef[block,j,i] = c/d
        return weight(((u*s[:,None,:])@coef@vt).sum(0)).ravel()

    def transpose(r):
        a = (u*s[:,None,:]).transpose(0,2,1)@weight(r.reshape(t,n))@vt.transpose(0,2,1)
        return (a[block,i,j]+(i!=j)*a[block,j,i])/d

    design = LinearOperator((len(y),rank),matvec=apply,rmatvec=transpose,dtype=float)
    v = np.cos(np.arange(rank))
    assert abs(y@apply(v)-v@transpose(y))<1.e-10
    c,status,steps,*_ = lsmr(design,y,atol=2.e-14,btol=2.e-14,maxiter=7000)
    residual = y-apply(c)
    sse = residual@residual
    relative = (np.linalg.norm(transpose(residual))/lower)**2/sse
    assert relative<1.e-10 and status in (1,2)
    dof = (t-1)*n-rank
    assert dof>0
    return dict(sigma2=sse/dof,gamma=gamma,rank=rank,dof=dof,ratio=lo/hi,zero=missing.tolist(),
                steps=steps,angle=angle,nullity=dim,relative=relative,
                perturbation=perturb/lo,zero_flows=(np.linalg.norm(x,axis=1)==0.).sum(1).tolist())


def day_prep(f,obs,truth,source,volts,base):
    u = rotated_scale(obs)
    if u["zero"]==u["zero_flows"]:
        _,original = passive.prep(f,obs,truth,source,volts,base)
        assert u["rank"]==original["rank"] and abs(u["gamma"]-original["gamma"])<1.e-12
        u["comparison"] = "flow"
        u["error"] = abs(u["sigma2"]/original["sigma2"]-1.)
    else:
        model,latent = ns.model_of(obs,load=False)
        assert not latent and abs(model.gamma-u["gamma"])<1.e-12
        u["comparison"] = "dense"
        u["error"] = abs(u["sigma2"]/model.sigma2-1.)
    assert u["error"]<1.e-9
    model = scores.observed_design(obs,u["sigma2"])
    ac = source[:,None]**2-volts**2
    gain = (source[:,None]*(1+base.v0_gain))**2-(volts*(1+base.v_gain))**2
    coef = coefficients(f)
    signal = scores.residuals(model,obs,truth,ac,gain,coef)
    return (model,signal,(obs["P"],obs["Q"]),tree(f.truth()[0]),coef),u


def subsets(l,n):
    common = l&n
    disputed = ordered(l^n)
    out = []
    for size in range(len(disputed)+1):
        for add in combinations(disputed,size):
            t = common|frozenset(add)
            if valid(t):
                out.append(t)
    assert l in out and n in out and len(out)==len(set(out))
    return out


def supports(y,q):
    return dict(removed=pruning.supports(y-q),added=pruning.supports(q-y))


def winner(candidates,values):
    ordered0 = sorted(candidates,key=lambda t:values[t]["score"])
    a = values[ordered0[0]]
    if len(ordered0)>1:
        b = values[ordered0[1]]
        assert b["score"]-a["score"]>PAD+a["gap"]+b["gap"]
    return ordered0[0]


def refits(inp,ts,family):
    values = {}
    for t in list(dict.fromkeys([*ts.values(),*family])):
        q = scores.fit(*inp,t)[0]
        assert q["gap"]<PAD/10.
        values[t] = q
    return values


def assess(example):
    name,r,f,v,ts,info,day,split = example
    obs,*a = ordered_input(f,split)
    hist,*b = passive.history(f)
    assert set(obs)==set(hist)
    for key in obs:
        assert np.max(np.abs(obs[key][:120]-hist[key][:120]))<1.e-10
    active,scale = day_prep(f,obs,*a)
    plain,scale0 = passive.prep(f,hist,*b)
    assert ts["Y"]==active[3]==plain[3]
    l,n,root,y = [ts[k]for k in ("L","N","R","Y")]
    assert tree(day["end_trace"]["prev"]["before"])==l
    assert tree(day["end_trace"]["new"]["final"])==n
    assert tree(day["end_trace"]["prev"]["final"])==root
    assert r["m"]==r["prev_polish"]==4.6 and r["logged_final_ok"]
    family = subsets(l,n)
    values = refits(active,ts,family)
    fixed = refits(plain,{k:ts[k]for k in ("L","N","R","P","Y","S")},[])
    h = lambda t:values[t]["score"]
    d_n,d_r = h(l)-h(n),h(l)-h(root)
    q = max(abs(h(ts[k])-r["H"][k])for k in ("L","N","R","L0"))
    assert q<.001,(name,q)
    for s in (d_n,d_r):
        assert abs(s)<1.e-8 or abs(s)>PAD
        assert abs(s-4.6)>PAD
    for name0,choices,threshold in (("A",[l,n],4.6),("B",[l,n],0.),
                                    ("C",[l,n,root],4.6),("D",[l,n,root],0.)):
        selected = min(choices,key=lambda t:h(t)+threshold*(t!=l))
        assert ts[name0]==selected
    assert ts["VAS"]==(n if h(n)<h(root)-4.6 else root)
    assert ts["VAS-M"]==ts["A"]
    assert r["root_swap"]["status"]==2
    if ts["A"]!=ts["B"]:
        assert min(abs(d_n-a)for a in r["breakpoints"])<2.e-5
    winner0 = winner(family,values)
    alt = {t:measures(t,y,v)for t in family}
    best = max(z["kept"] for z in alt.values())
    arg = min([t for t in family if alt[t]["kept"]==best],key=h)
    best_case = max(info[k]["kept"]for k in ("L","N"))
    assert best>=best_case
    def stats(t):
        return dict(**supports(l,t),H=h(t),gap=values[t]["gap"],**alt[t])

    def distance(a,b):
        return f.n-kept(ts[a],ts[b],v)
    diff = {k:distance(k[0],k[1]) for k in ["LN","LR","NR","LP","NP","BP","BS","NS","LS"]}
    assert abs(info["L"]["kept"]-info["N"]["kept"])<=diff["LN"]
    return dict(case=name,key=f.name,seed=f.seed,n=f.n,digest=scores.obs_hash(obs),
                passive_digest=scores.obs_hash(hist),active_scale=scale,passive_scale=scale0,
                length=len(split["days"][0]["hourly"]),delta=d_n,root_delta=d_r,checked=q,
                metrics=info,distances=diff,trees={k:supports(y,t) for k,t in ts.items()},
                values={k:values[t] for k,t in ts.items()},
                fixed={k:fixed[t] for k,t in ts.items() if t in fixed},
                assignments=[stats(t)for t in family],best=stats(arg),minimum=stats(winner0),
                maximum_gap=max(a["gap"] for a in list(values.values())+list(fixed.values())),
                compared=[len(values),len(fixed)])


def main():
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    start = time.perf_counter()
    initialise_inputs(args.data_root)
    out = []
    for i,u in enumerate(units(),1):
        try:
            out.append(assess(u))
        except Exception:
            print("failed",i,u[0])
            raise
        if i%8==0:
            print(i,u[0],round(time.perf_counter()-start,1))
    assert len(out)==len(set(z["case"] for z in out))==96
    assert all(z["length"]==24 for z in out)
    d = dict(cases=out,revision=REC,script_sha256=pruning.sha(__file__),
             elapsed=time.perf_counter()-start)
    with args.output.open("x",encoding="utf-8") as f:
        json.dump(d,f,default=lambda x:x.item(),allow_nan=False,sort_keys=True)
    print("checked",len(out),"switches",sum(z["trees"]["A"]!=z["trees"]["B"]for z in out))
    print("refits",np.sum([z["compared"]for z in out],axis=0))
    print("max gap",max(z["maximum_gap"]for z in out),"log deviation",max(z["checked"]for z in out))


if __name__=="__main__":
    main()
