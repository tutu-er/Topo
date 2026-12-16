"""The change of side of meter 61 on the same 53-meter line.

From topology_study after check_parent_competitors.py:
  python -B paper/check_boundary_61.py --data-root ROOT --competitors FILE --output new.json

Only fixed supports and two development records. Remove the realised
squared-voltage discrepancy of each meter separately, keeping the PCC,
measured powers, weights, scale and all other readings. This uses the
simulator's clean readings. It is a retrospective comparison.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from check_cabinet_derivations import children, feeder, initialise_inputs, ordered, rows, tree
import check_fixed_scores as scores
from check_local_gaps import score_moves
import check_passive_replication as passive
import check_reference_pruning as pruning
from check_window_change import decomposition

PAD = 1.e-5


def inputs(path):
    # The body of this script uses no MIP solver.
    import check_parent_competitors as competitors
    data = json.loads(path.read_bytes())
    assert data["script_sha256"]==pruning.sha(competitors.__file__)
    prior = {z["case"]:z for z in data["cases"]}
    result = []
    for days in (6,8):
        rec, = [r for n,r in rows(f"phaseM/xd_{days}d").items() if "A2p_1_n74_s84" in n]
        f = feeder(rec)
        obs,truth,src,volts,base = passive.history(f)
        inp,_ = passive.prep(f,obs,truth,src,volts,base)
        key = ("eight " if days==8 else "")+"A2p_1 s84"
        proof = prior[key]
        assert scores.obs_hash(obs)==proof["digest"]
        x = tree(rec["arms"]["XD"]["tree"])
        y = inp[3]
        parent, = x-y
        a,b = ordered(y-x)
        i = frozenset([61])
        assert (len(parent),len(a),len(b))==(53,22,31) and i<b and a|b==parent
        u = y-{b}|{b-i}
        l = y-{a,b}|{a|i,b-i}
        v = frozenset(range(f.n))
        kids = children(x,v)[parent]
        assert len(kids)==15 and min(kids[0])==28 and kids.index(i)==1
        # The observed response is V0sq - Vsq. A positive drop error
        # from the meter is true Vsq minus the recorded meter Vsq.
        err = volts**2-(obs["V0sq"][:,None]-obs["Y"])
        common = obs["V0sq"]-src**2
        assert np.max(abs(scale(inp[0],err+common[:,None])-inp[1][2][2]))<1.e-10
        point = SimpleNamespace(inp=inp,x=x,w=y,u=u,l=l,parent=parent,kids=kids,index=kids.index(i),
                                obs=obs,err=err,common=common,case=key,proof=proof)
        result.append(point)
    s,t = result
    assert all(getattr(s,k)==getattr(t,k) for k in ("x","u","l","w","parent","kids"))
    assert all(np.array_equal(s.obs[k],t.obs[k][:144]) for k in s.obs)
    assert np.max(abs(s.err-t.err[:144]))<1.e-12
    return result


def scale(m,a):
    part = a-m.gamma*a.mean(1,keepdims=True)
    return ((part-part.mean(0))/math.sqrt(m.sigma2)).ravel()


def meter(p,i):
    single = np.zeros_like(p.err)
    single[:,i] = p.err[:,i]
    return scale(p.inp[0],single)


def shifted(inp,delta):
    # Recompute only the transformed voltage data and the linear term.
    m,signal,*other = inp
    y,mu,errors,*blocks = signal
    errors = errors.copy()
    errors[2] -= delta
    y = y-delta
    model = SimpleNamespace(**vars(m))
    model.Yt = y.reshape(m.Yt.shape)*math.sqrt(m.sigma2)
    model.yy = y@y
    return model,(y,mu,errors,*blocks),*other


def factors(p):
    m = p.inp[0]
    z = np.array([[float(i in g) for i in range(m.n)] for g in p.kids])
    sc = np.sqrt(z.sum(1))
    w = (z-m.gamma*z.mean(1,keepdims=True))/sc[:,None]
    profile = np.stack([2.*(b@z.T)/(sc*math.sqrt(m.sigma2)) for b in (m.Pt,m.Qt)])
    return sc,w,profile


def matrix(p,fr):
    sc,w,profile = factors(p)
    a = fr.theta.reshape(2,-1)[:,fr.family.index(p.parent)]
    flow = a[0]*profile[0]+a[1]*profile[1]
    e = fr.r.reshape(p.err.shape)@w.T
    b = e.T@flow
    b = b+b.T
    np.fill_diagonal(b,0.)
    return b,sc,w,flow,e


def leading(m):
    values,vectors = np.linalg.eigh(m)
    assert values[-1]-values[-2]>1.e-6 and abs(vectors[0,-1])>1.e-7
    return values[-1],vectors[:,-1]*np.sign(vectors[0,-1])


def radii(p,fr):
    m,sc,w,flow,e = matrix(p,fr)
    d = len(m)
    ix,iy = np.triu_indices(d,1)
    c = np.array([(np.outer(flow[:,j],w[i])+np.outer(flow[:,i],w[j])).ravel()
                  for i,j in zip(ix,iy,strict=True)]).T
    assert np.max(abs(c.T@fr.r-m[ix,iy]))<1.e-10
    lam,x = leading(m)
    assert np.all(fr.live)
    a = fr.x/fr.l
    q,_ = np.linalg.qr(a,mode="reduced")
    v = c-q@(q.T@c)
    # The sole linear dependence is implied by the parent and child stems.
    assert np.linalg.norm(v@(sc[ix]*sc[iy]))<1.e-9
    sv = np.linalg.svd(v,compute_uv=False)
    assert sv[-1]<1.e-9 and sv[-2]>1.e-5
    y,mu,errors,_,_ = p.inp[1]
    parts = [mu,*errors]
    assert np.linalg.norm(sum(parts)-y)<1.e-8
    rows = []
    for i in range(d):
        choose = np.arange(d)!=i
        incident = (ix==i)|(iy==i)
        block = m[choose][:,choose]
        b,directions = np.linalg.eigh(block)
        assert b[-1]-b[-2]>1.e-5
        u = directions[:,-1]*np.sign(directions[:,-1]@x[choose])
        f = m[i,choose]
        margin = f@u
        nu = b[-1]
        assert lam>nu+1.e-6 and np.sign(margin)==np.sign(x[i])
        assert abs((lam-nu)*(x[choose]@u)-margin*x[i])<1.e-10
        j = c[:,incident]
        assert np.max(abs(j.T@fr.r-f))<1.e-10
        h0 = v[:,incident]@u
        tail = v[:,~incident]
        gram = tail.T@tail
        assert np.linalg.eigvalsh(gram).min()>1.e-5
        h = h0-tail@np.linalg.solve(gram,tail.T@h0)
        delta = -margin*h/(h@h)
        assert np.linalg.norm(q.T@delta)<1.e-9
        assert np.linalg.norm(c[:,~incident].T@delta)<1.e-9
        assert np.linalg.norm(delta.reshape(p.err.shape).mean(0))<1.e-10
        assert np.max(abs(fr.x.T@delta))<1.e-6
        sizes = sc[choose]
        direction = u-sizes*(sizes@u)/(sizes@sizes)
        changes = [f-margin*u, f-margin*direction/(direction@direction), f+j.T@delta]
        checks = []
        for g in changes:
            slack = nu-np.sum((g@directions[:,:-1])**2/(nu-b[:-1]))
            checks.append(slack)
            assert abs(g@u)<1.e-9
            if slack>0.:
                test = m.copy()
                test[i,choose] = test[choose,i] = g
                ell,vec = np.linalg.eigh(test)
                assert abs(nu-ell[-1])<1.e-9 and abs(vec[i,-1])<1.e-8
        assert checks[-1]>1.e-4
        assert abs((changes[-1]-f)@sizes)<1.e-9
        item = dict(child=sorted(p.kids[i]),coordinate=x[i],nu=nu,margin=margin,
                    unrestricted=abs(margin),balanced=abs(margin)/np.linalg.norm(direction),
                    voltage=np.linalg.norm(delta),slack=checks)
        if i==p.index:
            assert u[0]>0.
            left = e[:,i]*(flow[:,choose]@u)
            right = flow[:,i]*(e[:,choose]@u)
            assert abs(margin-left.sum()-right.sum())<1.e-9
            first = [part@h0 for part in parts]
            first.append(margin-h0@y)
            assert abs(sum(first)-margin)<1.e-9
            item.update(components=first,other_vector=u.tolist(),cross_row=f.tolist(),
                        days=np.column_stack([z.reshape(-1,24).sum(1) for z in (left,right)]).tolist())
        rows.append(item)
    assert all(min(range(d),key=lambda i:abs(rows[i][k]))==p.index
               for k in ("coordinate","unrestricted","balanced","voltage"))
    return dict(lambda_max=lam,rank=len(sv)-1,rows=rows)


def audit(p):
    base,fr = scores.fit(*p.inp,p.x)
    info = radii(p,fr)
    # KKT checks on the original score and the same three alternatives
    # under each individual voltage correction.
    plans = [g|parent for parent in (set(),{p.parent}) for g in (p.u,p.l,p.w)]
    table = []
    for label in ["recorded","all","pcc","all_but_61",*range(len(p.err[0]))]:
        if label=="recorded":
            inp = p.inp
        elif label=="all":
            inp = shifted(p.inp,p.inp[1][2][2])
        elif label=="pcc":
            inp = shifted(p.inp,scale(p.inp[0],np.broadcast_to(p.common[:,None],p.err.shape)))
        elif label=="all_but_61":
            inp = shifted(p.inp,p.inp[1][2][2]-meter(p,61))
        else:
            inp = shifted(p.inp,meter(p,label))
        line,frame = scores.fit(*inp,p.x)
        values = score_moves(inp,p.x,frame,plans)
        gap = max([frame.gap]+[v[1] for v in values.values()])
        assert gap<PAD
        prices = np.array([values[g][0] for g in plans]).reshape(2,3)
        changes = prices[:,:2]-prices[:,2:]
        m = matrix(p,frame)[0]
        _,vec = leading(m)
        other = np.arange(len(m))!=p.index
        _,small = leading(m[other][:,other])
        vote = m[p.index,other]@small
        assert np.sign(vec[p.index])==np.sign(vote)
        assert np.min(abs(changes))>2*PAD and min(abs(vec))>1.e-6
        if label=="recorded":
            assert abs(line["score"]-base["score"])<PAD
            assert abs(base["score"]-prices[0].min()-p.proof["release"]["removed"])<PAD
        if label in ("recorded",61):
            for g,h in zip(plans,prices.ravel(),strict=True):
                check = scores.fit(*inp,g)[0]
                assert abs(h-check["score"])<PAD
        table.append(dict(remove=label,coordinate=vec[p.index],margin=vote,signs=np.sign(vec).tolist(),
                          drop=changes[0].tolist(),keep=changes[1].tolist(),gap=gap))
    print(p.case,"removed",[(z["remove"],z["margin"],z["drop"]) for z in [table[0],table[65]]],
          "voting",sum(z["margin"]<0. for z in table[4:]),
          "scoring",sum(min(z["drop"])>0. for z in table[4:]),flush=True)
    return dict(case=p.case,digest=p.proof["digest"],row=info,corrections=table)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","competitors","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    both = inputs(args.competitors)
    cases = [audit(p) for p in both]
    selected = [a["row"]["rows"][p.index] for a,p in zip(cases,both,strict=True)]
    cross = np.stack([a["other_vector"] for a in selected])@np.stack([a["cross_row"] for a in selected]).T
    print("cross",cross,flush=True)
    trace = {}
    p = both[0]
    for which,extra in (("drop",set()),("keep",{p.parent})):
        vals = [decomposition([u.inp for u in both],z|extra)[0] for z in (p.u,p.l,p.w)]
        trace[which] = (np.stack(vals[:2])-vals[-1]).tolist()
        for j,a in enumerate(trace[which]):
            for k,idx in ((0,0),(1,-1)):
                assert abs(a[idx]-cases[k]["corrections"][0][which][j])<PAD
        print(which,"U-W",trace[which][0],flush=True)
    data = dict(cases=cases,cross=cross.tolist(),windows=trace,script_sha256=pruning.sha(__file__),
                competitors_sha256=pruning.sha(args.competitors))
    with args.output.open("x",encoding="utf8") as s:
        json.dump(data,s,default=lambda x:x.item(),allow_nan=False)


if __name__ == "__main__":
    main()
