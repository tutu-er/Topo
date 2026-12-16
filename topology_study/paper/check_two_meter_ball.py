"""Bound H on every tree at distance at most two for a supplied reference.

From topology_study, after check_price_limits.py, with NumPy 2+, SciPy and Numba:
  python -B paper/check_two_meter_ball.py --data-root ROOT --limits FILE --output new.json

Use the 24 passive windows where a fixed feasible witness already beats
the complete radius-one ball. No re-identification, probing or change of
regularisation. The same tree can occur for several pairs of deleted labels. Counts
here include those repeats, unlike the distinct one-meter counts.
"""

from __future__ import annotations

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
import time

import numba
import numpy as np

from check_cabinet_derivations import feeder, initialise_inputs, kept, ordered, rows, valid
import check_fixed_scores as scores
from check_local_gaps import score_moves
from check_one_meter_counts import alltrees
import check_passive_replication as passive
import check_price_limits as limits
import check_reference_pruning as pruning

PAD = 1.e-5


@numba.njit
def generate(n,b,inside):
    """All two successive attachments. A row stores optional support codes."""
    m = b+n-2
    # Positions are the root, internal vertices, internal edges, leaf edges.
    first = n-1+2*b
    count = (b+1)*(n+2*b) + m*(n+2*b+2)
    answer = np.full((count,b+2),-1,dtype=np.int32)
    width = np.empty(count,dtype=np.int32)
    temp = np.empty(m+2,dtype=np.int32)
    at = 0
    for i in range(first):
        dest = i-1 if 0<i<=b else i-b-1
        for k in range(b):
            include = i!=0 and inside[dest,k] and (i<=b or dest!=k)
            temp[k] = 4*k+int(include)
        p = b
        if i>b:
            temp[b] = 4*dest+1
            p += 1
        for k in range(n-2):
            temp[p+k] = 4*(b+k)
        temp[p+n-2] = 4*m+1
        for j in range(n+2*p):
            code = 4*m+1 if j==0 else temp[j-1 if j<=p else j-p-1]
            for k in range(p):
                old = temp[k]
                include = (j!=0 and inside[code//4,old//4] and (code&1)<=(old&1)
                           and (j<=p or code!=old))
                answer[at,k] = old+2*int(include)
            if j>p:
                answer[at,p] = code+2
            width[at] = p+int(j>p)
            at += 1
    assert at==count
    return answer,width


def support_table(y,n,i,j,templates):
    u = frozenset(range(n))-{i,j}
    reduced = frozenset(g&u for g in y if len(g&u)>=2)
    assert u not in reduced
    base = ordered(reduced)+[frozenset([m]) for m in sorted(u)]+[frozenset()]
    inside = np.array([[s<=g for g in base] for s in base],dtype=bool)
    key = (n,len(reduced),inside.tobytes())
    if key not in templates:
        # Cache at most a few position patterns. They do not depend on the data.
        if len(templates)>=12:
            templates.clear()
        templates[key] = generate(n,len(reduced),inside)
    table,width = templates[key]
    extra = [frozenset(),frozenset([i]),frozenset([j]),frozenset([i,j])]
    options = [s|t for s in base for t in extra]
    return options,table,width


def example(options, table, width, index):
    return frozenset(options[g] for g in table[index,:width[index]])


def small_tests():
    out = []
    for n in range(4,7):
        v = frozenset(range(n))
        i,j = n-2,n-1
        u = v-{i,j}
        groups = {}
        for t in alltrees(v):
            b = frozenset(g&u for g in t if len(g&u)>1)
            if u not in b:
                groups.setdefault(b,set()).add(t)
        for b,expected in groups.items():
            options,table,width = support_table(b,n,i,j,{})
            got = {example(options,table,width,k) for k in range(len(table))}
            assert len(table)==len(got) and got==expected
        out.append(dict(n=n,bases=len(groups),trees=sum(map(len,groups.values()))))
    return out


@numba.njit
def changed(table,width,old,new,count):
    """Positions of removed and added groups among the old and the proposed columns."""
    trial = len(table)
    d = np.empty_like(table)
    a = np.empty_like(table)
    lost = np.zeros(trial,dtype=np.int32)
    added = np.zeros(trial,dtype=np.int32)
    for i in range(trial):
        mask = (1<<count)-1
        for h in range(width[i]):
            z = table[i,h]
            if old[z]>=0:
                assert mask&(1<<old[z])
                mask ^= 1<<old[z]
            else:
                assert new[z]>=0
                a[i,added[i]] = new[z]
                added[i] += 1
        j = 0
        while mask:
            if mask&1:
                d[i,lost[i]] = j
                lost[i] += 1
            mask >>= 1
            j += 1
        assert abs(added[i]-lost[i])<=2 and added[i]-lost[i]==width[i]-count
    return d,a,lost,added


def raw_columns(model,family):
    n = model.n
    z = np.zeros((len(family),n))
    for i,g in enumerate(family):
        z[i,list(g)] = 1.
    w = z-model.gamma*z.mean(1,keepdims=True)
    scale = 2./math.sqrt(model.sigma2)
    flow = np.stack([z@(scale*p.T) for p in (model.Pt,model.Qt)],axis=1)
    size = np.linalg.norm(flow,axis=2)*np.linalg.norm(w,axis=1)[:,None]
    w = np.repeat(w,2,axis=0)
    size = size.ravel()
    direction = flow.reshape(len(w),-1)/np.where(size>0.,size,1.)[:,None]
    return w,direction,size


def gram(x,y):
    return (x[0]@y[0].T)*(x[1]@y[1].T)


def old_system(inp,fr,family):
    m = inp[0]
    x = raw_columns(m,family)
    matrix = gram(x,x)
    zero = np.flatnonzero(x[2]==0.)
    matrix[zero,zero] = 1.
    inverse = np.linalg.inv(matrix)
    inverse = .5*(inverse+inverse.T)
    ids = [fr.family.index(g) for g in family]
    theta = fr.theta.reshape(2,-1)[:,ids].T.ravel()*x[2]
    r = fr.r.reshape(m.Yt.shape)
    original = np.einsum("ij,ij->i",x[0]@r.T,x[1])
    # Inactive artificial directions have cap zero.
    gap = np.maximum(original,0.)@x[2]-original@theta
    assert abs(gap-fr.gap)<1.e-6
    assert np.linalg.norm(matrix@inverse-np.eye(len(theta)),ord=np.inf)<1.e-7
    return x,r,theta,matrix,inverse,max(gap,fr.gap)


def system(model,base,original,options):
    n0 = len(original)
    old = {g:i for i,g in enumerate(original)}
    candidates = [g for g in options if g not in old and len(g)>1]
    new = {g:i for i,g in enumerate(candidates)}
    assert len(new)==len(candidates)
    origin = np.array([old.get(g,-1) for g in options])
    add = np.array([new.get(g,-1) for g in options])
    x,r,theta,matrix,v,gap = base
    b = raw_columns(model,candidates)
    cross = gram(x,b)
    proj = v@cross
    other = gram(b,b)
    zero = np.flatnonzero(b[2]==0.)
    other[zero,zero] = 1.
    residual = other-cross.T@proj
    residual = .5*(residual+residual.T)
    grad = np.einsum("ij,ij->i",b[0]@r.T,b[1])
    # Remainders for a non-exact inverse. The entries are independent
    # of the kept portion of a particular tree.
    prec = v[:,:2*n0]
    defect = np.eye(len(v),2*n0)-matrix@prec
    remainder = cross-matrix@proj

    def errors(a,c):
        return np.array([np.abs(a).sum(0),x[2]@np.abs(a),np.max(np.abs(c),axis=0)]).T.copy()

    data = (v[:2*n0,:2*n0].copy(),proj[:2*n0].copy(),residual,theta[:2*n0],grad,
            b[2],errors(defect,prec),errors(remainder,proj),gap)
    return origin,add,data


@numba.njit
def factor(matrix, L, n):
    for i in range(n):
        for j in range(i+1):
            val = matrix[i,j]
            for k in range(j):
                val -= L[i,k]*L[j,k]
            if i==j:
                if val<=1.e-11:
                    return False
                L[i,j] = math.sqrt(val)
            else:
                L[i,j] = val/L[j,j]
    return True


@numba.njit
def lower_bounds(d, a, lost, added, beta, goal, v,proj,residual,theta,grad,cap,defect,remainder,gap):
    # Trial dual multipliers use two small Cholesky solves. No optimality
    # of these trials is assumed in the reported lower bound.
    n = 2*d.shape[1]
    idx = np.empty(n,dtype=np.int32)
    col = np.empty(n,dtype=np.int32)
    m = np.empty((n,n))
    L = np.empty((n,n))
    W = np.empty((n,n))
    mat = np.empty((n,n))
    Q = np.empty((n,n))
    A = np.empty((n,n))
    t = np.empty(n)
    c = np.empty(n)
    amp = np.empty(n)
    rhs = np.empty(n)
    mult = np.empty(n)
    active = np.empty(n,dtype=np.int32)
    bounds = np.full(len(lost),-np.inf)
    for h in range(len(lost)):
        p,q = 2*lost[h],2*added[h]
        if not p and not q:
            bounds[h] = 0.
            continue
        for i in range(p):
            idx[i] = 2*d[h,i//2]+i%2
        for j in range(q):
            col[j] = 2*a[h,j//2]+j%2
        for i in range(p):
            for j in range(i+1):
                m[i,j] = v[idx[i],idx[j]]
        if not factor(m,L,p):
            continue
        for i in range(p):
            val = theta[idx[i]]
            for k in range(i):
                val -= L[i,k]*t[k]
            t[i] = val/L[i,i]
            for j in range(q):
                val = proj[idx[i],col[j]]
                for k in range(i):
                    val -= L[i,k]*W[k,j]
                W[i,j] = val/L[i,i]
        for i in range(q):
            val = grad[col[i]]
            for k in range(p):
                val += W[k,i]*t[k]
            c[i] = val
            for j in range(i+1):
                val = residual[col[i],col[j]]
                for k in range(p):
                    val += W[k,i]*W[k,j]
                mat[i,j] = mat[j,i] = val
            active[i] = 0
        # If an unrestricted trial is too weak, try the encountered faces.
        for turn in range(6):
            for i in range(q):
                rhs[i] = c[i]
                for j in range(i+1):
                    if not active[i] and not active[j]:
                        A[i,j] = mat[i,j]
                    else:
                        A[i,j] = 1. if i==j else 0.
                if active[i]:
                    rhs[i] = cap[col[i]] if active[i]==1 else 0.
                else:
                    for j in range(q):
                        if active[j]==1:
                            rhs[i] -= mat[i,j]*cap[col[j]]
            if not factor(A,Q,q):
                break
            for i in range(q):
                val = rhs[i]
                for j in range(i):
                    val -= Q[i,j]*amp[j]
                amp[i] = val/Q[i,i]
            for i in range(q-1,-1,-1):
                val = amp[i]
                for j in range(i+1,q):
                    val -= Q[j,i]*amp[j]
                amp[i] = val/Q[i,i]
            for i in range(p-1,-1,-1):
                val = t[i]
                for k in range(q):
                    val -= W[i,k]*amp[k]
                for j in range(i+1,p):
                    val -= L[j,i]*mult[j]
                mult[i] = val/L[i,i]
            # Evaluate the affine lower bound at any (amp,mult).
            val = beta*((q-p)//2)-gap
            e1 = 0.
            e2 = 0.
            large = 0.
            for i in range(p):
                lam = mult[i]
                col0 = idx[i]
                prod = 0.
                for j in range(p):
                    prod += v[col0,idx[j]]*mult[j]
                val += lam*(theta[col0]-.5*prod)
                e1 += abs(lam)*defect[col0,0]
                e2 += abs(lam)*defect[col0,1]
                large += abs(lam)*defect[col0,2]
            update = False
            for i in range(q):
                col0 = col[i]
                prod = 0.
                for j in range(q):
                    prod += residual[col0,col[j]]*amp[j]
                dual = grad[col0]-prod
                for k in range(p):
                    dual += proj[idx[k],col0]*mult[k]
                val -= .5*amp[i]*prod+cap[col0]*max(dual,0.)
                e1 += abs(amp[i])*remainder[col0,0]
                e2 += abs(amp[i])*remainder[col0,1]
                large += abs(amp[i])*remainder[col0,2]
                if active[i]==0:
                    if amp[i]<-1.e-8 or amp[i]>cap[col0]+1.e-8:
                        active[i] = -1 if amp[i]<0. else 1
                        update = True
                elif (active[i]==-1 and dual>1.e-8) or (active[i]==1 and dual < -1.e-8):
                    active[i] = 0
                    update = True
            val -= e2+.5*e1*large
            if np.isfinite(val) and val>bounds[h]:
                bounds[h] = val
            if not update or bounds[h]>goal+PAD:
                break
    return bounds


def review(inp, record, max_pairs=None):
    n = inp[0].n
    v = frozenset(range(n))
    y = inp[3]
    assert max(map(len,y))<n-2
    beta = math.log(inp[0].N)-1.96
    base,fr = scores.fit(*inp,y)
    order = ordered(y)
    x = old_system(inp,fr,order+[frozenset([i]) for i in range(n)]+[v])
    start = time.perf_counter()
    best,leader = 0.,y
    cache = {y:(0.,0.)}
    templates = {}
    total = examined = checked = unresolved = 0
    smallest_slack = math.inf
    min_skipped = math.inf
    worst = fr.gap
    for k,(i,j) in enumerate(combinations(range(n),2),1):
        if max_pairs and k>max_pairs:
            break
        options,table,width = support_table(y,n,i,j,templates)
        origin,add,data = system(inp[0],x,order,options)
        args = changed(table,width,origin,add,len(y))
        bounds = lower_bounds(*args,beta,best,*data)
        total += len(table)
        examined += 1
        assert not np.isnan(bounds).any()
        unresolved += int(np.isneginf(bounds).sum())
        candidates = set(np.flatnonzero(bounds<=best+PAD))
        if k<=2:
            candidates.update(np.arange(0,len(table),max(1,len(table)//70)))
        # Test the tightest unused lower bound on each pair of labels.
        others = np.flatnonzero(bounds>best+PAD)
        if len(others):
            cur = others[int(np.argmin(bounds[others]))]
            min_skipped = min(min_skipped,bounds[cur])
            if k%30==0 or k<=5:
                candidates.add(cur)
        positions = {example(options,table,width,q):q for q in sorted(candidates)}
        assert len(positions)==len(candidates)
        fresh = [s for s in positions if s not in cache]
        for z in range(0,len(fresh),96):
            batch = fresh[z:z+96]
            assert all(valid(t) and len(t)==width[positions[t]] for t in batch)
            values = score_moves(inp,y,fr,batch)
            for t,(f,err,_) in values.items():
                delta = f-base["score"]
                worst = max(worst,err+fr.gap)
                cache[t] = (delta,err+fr.gap)
                if delta<best:
                    best,leader = delta,t
        for t,z in positions.items():
            checked += 1
            delta,error = cache[t]
            assert bounds[z] <= delta+error+PAD
            smallest_slack = min(smallest_slack,delta-bounds[z])
        if k%500==0:
            print("pair",k,"of",n*(n-1)//2,total,len(cache)-1,round(best,6),
                  round(time.perf_counter()-start,1),flush=True)
    direct = scores.fit(*inp,leader)[0]
    assert min_skipped>best+PAD and abs(best-direct["score"]+base["score"])<PAD
    assert worst<PAD
    if max_pairs is None:
        assert examined==math.comb(n,2)
        assert best<=record["radius_one"]+PAD
    within = best-record["value"]
    return dict(case=record["case"],n=n,witness=record["value"],radius_one=record["radius_one"],
                radius_two=best,separation=within,loss=n-kept(leader,y,v),
                dropped=pruning.supports(y-leader),added=pruning.supports(leader-y),
                smallest_slack=smallest_slack,first_omitted=min_skipped,enumerated=total,
                checked=checked,refits=len(cache)-1,failed=unresolved,pairs=examined,max_gap=worst,
                seconds=time.perf_counter()-start)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","limits","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--progress",type=Path)
    parser.add_argument("--sample",type=int)
    args = parser.parse_args()
    for path in (args.output,args.progress):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    stage = json.loads(args.limits.read_bytes())
    assert stage["script_sha256"]==pruning.sha(limits.__file__)
    focus = {r["case"]:r for r in stage["limits"]["extended"]["exclusions"] if r["loss"]==2}
    assert len(focus)==24
    digests = {q["case"]:q["digest"] for q in stage["cases"]}
    tests = small_tests()
    print("small",tests,flush=True)
    start = time.perf_counter()
    out = []
    for days in (6,8):
        for _,entry in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(entry)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            if key not in focus:
                continue
            if args.sample and key not in ("A1_0 s82","M0_0 s82","M2p_1 s81","M2s_0 s81"):
                continue
            obs,*detail = passive.history(f)
            assert scores.obs_hash(obs)==digests[key]
            inp,_ = passive.prep(f,obs,*detail)
            print("case",key,"n",f.n,flush=True)
            item = review(inp,focus.pop(key),args.sample)
            item["digest"] = digests[key]
            out.append(item)
            if args.progress:
                with args.progress.open("a",encoding="utf8") as s:
                    print(json.dumps(item,default=lambda a:a.item(),allow_nan=False),file=s)
            print(key,item["enumerated"],item["refits"],item["failed"],item["radius_two"],
                  item["separation"],item["max_gap"],round(item["seconds"],2),flush=True)
    if args.sample is None:
        assert not focus and len(out)==24
    data = dict(cases=out,sample=args.sample,small=tests,seconds=time.perf_counter()-start,
                limits_sha256=pruning.sha(args.limits),script_sha256=pruning.sha(__file__),
                numpy=np.__version__,numba=numba.__version__)
    with args.output.open("x",encoding="utf8") as s:
        json.dump(data,s,default=lambda a:a.item(),allow_nan=False)


if __name__ == "__main__":
    main()
