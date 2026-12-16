"""Check every three-meter lift of the fixed references with a strict two-meter exclusion.

After check_two_meter_ball.py. From topology_study, with single-threaded BLAS:
  python -B paper/check_three_meter_ball.py --data-root ROOT --balls FILE --output new.json

This evaluates a fixed family. It does not run an estimator. A completion
with several deletion sets is counted once for each such set. Arithmetic
is floating point. The script checks the relaxation and the attained
score independently on small trees and on selected lifts of the inputs.
Use --sample K for a non-exhaustive arithmetic check.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
from itertools import combinations, product
import json
import math
from pathlib import Path
import time
from types import SimpleNamespace

import numba
import numpy as np

from check_cabinet_derivations import feeder, initialise_inputs, kept, ordered, rows, valid
import check_fixed_scores as scores
from check_local_gaps import score_moves
from check_one_meter_counts import alltrees
import check_passive_replication as passive
import check_reference_pruning as pruning
import check_two_meter_ball as ball

PAD = 1.e-5
SCREEN = 1.e-3


def count(m,b,k):
    if k==0:
        return 1
    return (b+1)*count(m+1,b,k-1)+(m+b)*count(m+1,b+1,k-1)


def structure(n,y,ids):
    u = frozenset(range(n))-set(ids)
    core = ordered(frozenset(g&u for g in y if len(g&u)>=2))
    assert u not in core
    b = len(core)
    at = core+[frozenset([j]) for j in sorted(u)]
    # Root, old internal vertices, and subdivisions along each old edge.
    rule = [(-1,False)]+[(i,False) for i in range(b)]+[(i,True) for i in range(len(at))]
    ancestors = sorted(range(b),key=lambda i:-len(at[i]))
    paths = [[j for j in ancestors if g<at[j]]+[i] for i,g in enumerate(at)]
    return SimpleNamespace(n=n,ids=ids,b=b,at=at,z=len(at),rule=rule,paths=paths)


@lru_cache(maxsize=64)
def local_trees(active,edge):
    # An edge includes a placeholder for the old subtree. At a vertex
    # attach a forest of pure new-label groups, possibly the whole set.
    v = frozenset(active)|({-1} if edge else set())
    if len(v)<2:
        return (frozenset(),)
    return tuple(t for sub in alltrees(v)
                 for t in ((sub|{v},) if edge else (sub,sub|{v})))


def lifts(c,choice):
    extras = {}
    grow = {}
    for meter,which in zip(c.ids,choice,strict=True):
        extras.setdefault(which,[]).append(meter)
        node,edge = c.rule[which]
        if node>=0:
            for g in c.paths[node]:
                if not (edge and g==node):
                    grow.setdefault(g,set()).add(meter)
    lower = {g:c.at[g]|z for g,z in grow.items()}
    fixed = frozenset(lower.get(g,c.at[g]) for g in range(c.b))
    decorations = []
    for which,active in extras.items():
        node,edge = c.rule[which]
        if not edge and len(active)==1:
            continue
        options = local_trees(tuple(active),edge)
        if edge:
            old = lower.get(node,c.at[node])
            options = [frozenset((g-{-1})|old if -1 in g else g for g in t) for t in options]
        decorations.append(options)
    for other in product(*decorations):
        yield fixed.union(*other)


def small():
    results = []
    for n in range(5,8):
        v = frozenset(range(n))
        ids = tuple(range(n-3,n))
        u = v-set(ids)
        leaves = {}
        for t in alltrees(v):
            h = frozenset(g&u for g in t if len(g&u)>1)
            if u not in h:
                leaves.setdefault(h,set()).add(t)
        for h,expected in leaves.items():
            c = structure(n,h,ids)
            out = [t for pos in product(range(len(c.rule)),repeat=3) for t in lifts(c,pos)]
            assert len(out)==len(expected)==count(n-3,c.b,3) and set(out)==expected
        results.append(dict(n=n,bases=len(leaves),total=sum(map(len,leaves.values()))))
    return results


@numba.njit
def assemble(ar,space,power,lin):
    # (a,a) is an ordinary line. (a,b), a!=b, is its symmetric cross term.
    n = len(ar)
    gram = np.empty((n*2,n*2))
    rhs = np.empty(2*n)
    for i in range(n):
        a,b = ar[i,0],ar[i,1]
        for k in range(2):
            rhs[2*i+k] = lin[a,b,k]+(lin[b,a,k] if a!=b else 0.)
        for j in range(i+1):
            c,d = ar[j,0],ar[j,1]
            for k in range(2):
                for l in range(2):
                    x = space[a,c]*power[b,d,k,l]
                    if a!=b:
                        x += space[b,c]*power[a,d,k,l]
                    if c!=d:
                        x += space[a,d]*power[b,c,k,l]
                    if a!=b and c!=d:
                        x += space[b,d]*power[a,c,k,l]
                    gram[2*i+k,2*j+l] = gram[2*j+l,2*i+k] = x
    norm = np.sqrt(np.diag(gram))
    null = 0
    for i in range(2*n):
        if norm[i]==0.:
            # Use a tiny orthogonal column for a zero direction.
            # Its full worst-case cost is subtracted below.
            gram[i,i] = 1.e-12
            norm[i] = 1.e-6
            null += 1
        rhs[i] /= norm[i]
    for i in range(2*n):
        for j in range(2*n):
            gram[i,j] /= norm[i]*norm[j]
    return gram,rhs,norm,null


@lru_cache(maxsize=32)
def columns(n,z):
    return np.array([(i,i) for i in range(n)]+list(combinations(range(z,z+3),2))
                    +[(z+i,j) for i in range(3) for j in range(z)],dtype=np.int64)


def project(s,c):
    # Shared columns are the core branches, the three leaves, the
    # mandatory root, and the three free interactions among the leaves.
    m = s.inp[0]
    z = c.z
    groups = c.at+[frozenset([i]) for i in c.ids]+[s.v]
    n = len(groups)
    p = 2*(n+3)
    tags = np.zeros((n,m.n))
    for i,g in enumerate(groups):
        tags[i,list(g)] = 1.
    space = tags-m.gamma*tags.mean(1,keepdims=True)
    power = np.stack([tags@a for a in s.powers],axis=1).reshape(n*2,-1)
    spatial = space@space.T
    timegram = (power@power.T).reshape(n,2,n,2).transpose(0,2,1,3).copy()
    rhs = (space@s.obs.T@power.T).reshape(n,n,2)
    raw,y,norm,null = assemble(columns(n,z),spatial,timegram,rhs)
    # A nonnegative multiplier on an aggregate, zero on the free pairs.
    eta = np.zeros(p)
    for i,g in enumerate(groups):
        if g in s.dual:
            eta[2*i:2*i+2] = s.dual[g]
    eta /= norm[:p]
    g = np.ascontiguousarray(raw[:p,:p])
    v = np.linalg.inv(g)
    v = .5*(v+v.T)
    assert np.max(abs(g@v-np.eye(p)))<1.e-8
    p0 = y[:p]+eta
    t = v@p0
    basis = np.ascontiguousarray(raw[:p,p:])
    proj = v@basis
    k = raw[p:,p:]-basis.T@proj
    k = .5*(k+k.T)
    h = y[p:]-basis.T@t
    const = .5*(m.yy-p0@t)+s.price*c.b-s.base
    # No aggregate contains more than all optional lines plus a
    # singleton. The mandatory root is represented separately.
    const -= .5e-12*null*(len(s.y)+4)**2
    # For a path constraint the normalized mixed coefficient times
    # (norm of core / norm of mixed) equals the normalized core coefficient.
    scale = (norm[:2*z]/norm[p:].reshape(3,-1)).copy()
    return SimpleNamespace(z=2*z,p=p,V=v,P=proj,t=t,K=k,h=h,constant=const,scale=scale,size=norm[p:],null=null)


@numba.njit
def port_values(paths,lengths,b,k,v,t,proj,h,scale):
    """One proposal for each position. Box-free multipliers need not be optimal."""
    z = len(k)
    count = 1+b+z//2
    u = np.zeros((z,count))
    lam = np.zeros((z,count))
    mask = np.zeros((count,z))
    value = np.zeros(count)
    norm = np.zeros(count)
    trans = np.zeros((z,z))
    for choice in range(1,count):
        edge = choice>b
        g = choice-1-b*int(edge)
        width = lengths[g]
        tied = width-2*int(edge)
        size = width+tied
        arr = np.empty((size,size))
        rhs = np.empty(size)
        pos = paths[g]
        for i in range(width):
            row = pos[i]
            rhs[i] = h[row]
            for j in range(width):
                arr[i,j] = k[row,pos[j]]
            mask[choice,row] = 1.
        for i in range(tied):
            row = pos[i]
            rhs[i+width] = t[row]
            for j in range(width):
                a = proj[row,pos[j]]+(scale[row] if i==j else 0.)
                arr[width+i,j] = arr[j,width+i] = a
            for j in range(tied):
                arr[width+i,width+j] = -v[row,pos[j]]
        if edge:
            # Only the last two rows of each path whitening are new.
            top = np.ascontiguousarray(arr[:width,:width])
            w = np.linalg.inv(np.linalg.cholesky(top))
            for i in range(width-2,width):
                for j in range(width):
                    trans[pos[i],pos[j]] = w[i,j]
        sol = np.linalg.solve(arr,rhs)
        change = arr@sol-rhs
        assert np.max(np.abs(change))<1.e-8
        value[choice] = .5*(sol@(change-rhs))
        for i in range(width):
            u[pos[i],choice] = sol[i]
        for i in range(tied):
            lam[pos[i],choice] = sol[width+i]
    # Check whitening on each path and bound stationarity errors.
    mat = trans@k@trans.T
    for g in range(len(lengths)):
        for i in range(lengths[g]):
            for j in range(lengths[g]):
                assert abs(mat[paths[g,i],paths[g,j]]-(1. if i==j else 0.))<1.e-8
    for choice in range(1,count):
        g = choice-1-b*int(choice>b)
        for i in range(lengths[g]):
            row = paths[g,i]
            norm[choice] += 1.e-8*np.abs(trans[row]).sum()
    return u,lam,value,trans,mask,norm



@numba.njit
def stabilise(paths,lengths,z,k):
    # A meter can have a zero active-power profile. Two incident
    # columns may then coincide. Regularise only deficient pivots.
    ridge = np.zeros(3*z)
    work = np.empty((paths.shape[1],paths.shape[1]))
    for i in range(3):
        for g in range(len(lengths)):
            for j in range(lengths[g]):
                a = i*z+paths[g,j]
                for t in range(j+1):
                    b = i*z+paths[g,t]
                    val = k[a,b]
                    for r in range(t):
                        val -= work[j,r]*work[t,r]
                    if t==j:
                        if val<2.e-6:
                            assert val>-1.e-7
                            add = 2.e-6-val
                            k[a,a] += add
                            ridge[a] += add
                            val += add
                        work[j,j] = math.sqrt(val)
                    else:
                        work[j,t] = val/work[t,t]
    return ridge

def ports(c,data):
    z = data.z
    lengths = np.array([2*len(p) for p in c.paths],dtype=np.int64)
    paths = np.zeros((len(lengths),max(lengths)),dtype=np.int64)
    for j,path in enumerate(c.paths):
        paths[j,:lengths[j]:2] = 2*np.array(path)
    paths[:,1::2] = paths[:,::2]+1
    c.paths_array,c.lengths = paths,lengths
    ridge = stabilise(paths,lengths,z,data.K)
    # A chain projecting to one g has at most four levels when
    # three meters have been removed. Deduct an upper bound for
    # the extra loss on every physically feasible completion.
    data.deduction = 8.*(ridge@np.square(data.size))
    data.constant -= data.deduction
    result = []
    for i in range(3):
        part = slice(i*z,(i+1)*z)
        u,w,a,trans,ind,err = port_values(paths,lengths,c.b,data.K[part,part].copy(),
            data.V[:z,:z].copy(),data.t[:z],data.P[:z,part].copy(),data.h[part],data.scale[i])
        result.append(SimpleNamespace(U=u,L=w,arc=a,W=trans,ind=ind,part=part,err=err))
    return result


def pair_data(data,a,b):
    z = data.z
    k = data.K[a.part,b.part]
    p = data.P[:z]
    v = data.V[:z,:z]
    first = k@b.U+p[:,a.part].T@b.L
    second = k.T@a.U+p[:,b.part].T@a.L
    cost = a.U.T@first+a.L.T@(p[:,b.part]@b.U-v@b.L)
    x = np.sqrt(a.ind@np.square(a.W@first))+.5*a.err[:,None]
    y = np.sqrt(np.square(b.W@second).T@b.ind.T)+.5*b.err[None,:]
    rho = np.sqrt(a.ind@np.square(a.W@k@b.W.T)@b.ind.T)
    # Allow more than the path whitening tolerance checked above.
    return (cost,1.00001*x+1.e-8,1.00001*y+1.e-8,1.00001*rho+1.e-8)


@numba.njit
def remainder(a,b,c,x,y,z):
    # 1/2 d' (I-C)^(-1) d, where d=(a,b,c) and C_12=x,C_13=y,C_23=z.
    det = 1.-x*x-y*y-z*z-2.*x*y*z
    if det<=1.e-7 or max(x,y,z)>=1.:
        return np.inf
    v = (1.-z*z)*a*a+(1.-y*y)*b*b+(1.-x*x)*c*c
    v += 2.*((x+y*z)*a*b+(y+x*z)*a*c+(z+x*y)*b*c)
    return .5*v/det


@numba.njit
def cover(base,price,b,k1,k2,k3,xy,xz,yz,target):
    # Lower bound all choices of the third attachment at once. All
    # terms used in the quadratic correction are nonnegative and the
    # inverse increases componentwise until the definiteness test fails.
    n = len(k1)
    rejected = []
    row = np.zeros((n,8))
    for i in range(n):
        for k in range(n):
            z = price*(k>b and k!=i)
            x = xz[0][i,k]+z
            y = yz[0][i,k]+z
            w = x+k3[k]
            if k==0 or w<row[i,0]:
                row[i,0] = w
            # When the two minima are added, subtract one edge cost.
            if k==0 or y-price*(k>b)<row[i,1]:
                row[i,1] = y-price*(k>b)
            for j in range(1,4):
                row[i,1+j] = max(row[i,1+j],xz[j][i,k])
                row[i,4+j] = max(row[i,4+j],yz[j][i,k])
    pruned = 0
    for i in range(n):
        for j in range(n):
            v0 = base+k1[i]+k2[j]+xy[0][i,j]+price*(int(i>b)+int(j>b and j!=i))
            coarse = remainder(xy[1][i,j]+row[i,2],xy[2][i,j]+row[j,5],row[i,3]+row[j,6],
                               xy[3][i,j],row[i,4],row[j,7])
            if v0+row[i,0]+row[j,1]-coarse>target:
                pruned += n
                continue
            for k in range(n):
                v = v0+k3[k]+xz[0][i,k]+yz[0][j,k]+price*(k>b and k!=i and k!=j)
                adj = remainder(xy[1][i,j]+xz[1][i,k],xy[2][i,j]+yz[1][j,k],
                                xz[2][i,k]+yz[2][j,k],xy[3][i,j],xz[3][i,k],yz[3][j,k])
                if not v-adj>target:
                    rejected.append((i,j,k))
    return rejected,pruned

@numba.njit
def joint(choices,ids,lengths,b,z,scale,h,k,p,t,v,const,price,goal):
    # Joint saddle point of the small relaxation. A numerical difficulty
    # leaves the entire tuple to the independent support-level test.
    left = []
    values = np.full(len(choices),-np.inf)
    width = ids.shape[1]*3
    added = np.empty(width,dtype=np.int64)
    bound = np.empty(width,dtype=np.int64)
    mat = np.empty((2*width,2*width))
    rhs = np.empty(2*width)
    sol = np.empty(2*width)
    for row in range(len(choices)):
        pos = choices[row]
        q = 0
        r = 0
        extra = 0
        for i in range(3):
            if pos[i]==0:
                continue
            edge = pos[i]>b
            group = pos[i]-1-b*int(edge)
            n = lengths[group]
            if edge and not (i>0 and pos[i]==pos[0] or i==2 and pos[i]==pos[1]):
                extra += 1
            for j in range(n):
                added[q] = i*z+ids[group,j]
                if not edge or j<n-2:
                    bound[r] = q
                    r += 1
                q += 1
        for i in range(q):
            rhs[i] = h[added[i]]
            for j in range(i+1):
                mat[i,j] = k[added[i],added[j]]
        for i in range(r):
            ii = added[bound[i]]
            old = ii%z
            rhs[q+i] = t[old]
            for j in range(q):
                mat[q+i,j] = p[old,added[j]]+(scale[ii] if bound[i]==j else 0.)
            for j in range(i+1):
                mat[q+i,q+j] = -v[old,added[bound[j]]%z]
        # LDL pivots must have one sign on K, the other on the
        # negative Schur complement. Only forward substitution is
        # needed for the value of the inverse quadratic form.
        value = const+price*extra
        passed = True
        for i in range(q+r):
            x = rhs[i]
            for j in range(i):
                delta = mat[i,j]
                for u in range(j):
                    delta -= mat[i,u]*mat[j,u]*mat[u,u]
                mat[i,j] = delta/mat[j,j]
                x -= mat[i,j]*sol[j]
            y = mat[i,i]
            for j in range(i):
                y -= mat[i,j]*mat[i,j]*mat[j,j]
            if (i<q and y<1.e-8) or (i>=q and y>-1.e-8):
                passed = False
                break
            mat[i,i] = y
            sol[i] = x
            value -= .5*x*x/y
        if passed and np.isfinite(value):
            values[row] = value
        if not passed or not np.isfinite(value) or value<=goal:
            left.append(row)
    return left,values


def refine_positions(c,p,remaining,price,goal):
    if not remaining:
        return remaining
    choices = np.array(remaining,dtype=np.int64)
    left,_ = joint(choices,c.paths_array,c.lengths,c.b,p.z,p.scale.ravel(),p.h,p.K,p.P,p.t,p.V,
                 p.constant,price,goal)
    return [remaining[j] for j in left]


def direct(p,arcs,pairs,beta,b,pos):
    """Bound a single triple without the norm majorant, for cross-checks."""
    indices = np.concatenate([np.flatnonzero(a.ind[x])+a.part.start
                              for a,x in zip(arcs,pos,strict=True)])
    zj = np.zeros(3*p.z)
    lam = np.zeros(p.p)
    for a,j in zip(arcs,pos,strict=True):
        zj[a.part] = a.U[:,j]
        lam[:p.z] += a.L[:,j]
    linear = p.h-p.P.T@lam
    for i,(a,j) in enumerate(zip(arcs,pos,strict=True)):
        linear[a.part] -= p.scale[i]*a.L[:,j]
    raw = p.constant-lam@(p.t+.5*p.V@lam)+zj@(.5*p.K@zj-linear)
    total = p.constant+sum(a.arc[i] for a,i in zip(arcs,pos,strict=True))
    size = np.zeros(3)
    corr = np.eye(3)
    for mat,(i,j) in zip(pairs,combinations(range(3),2),strict=True):
        d = pos[i],pos[j]
        total += mat[0][d]
        size[i] += mat[1][d]
        size[j] += mat[2][d]
        corr[i,j] = corr[j,i] = -mat[3][d]
    assert abs(total-raw)<1.e-6
    adj = remainder(*size,-corr[0,1],-corr[0,2],-corr[1,2])
    if not np.isfinite(adj):
        return -np.inf,-np.inf
    if len(indices):
        sub = p.K[np.ix_(indices,indices)]
        grad = (p.K@zj-linear)[indices]
        exact = .5*grad@np.linalg.solve(sub,grad)
    else:
        exact = 0.
    assert adj>=exact-1.e-7
    if np.isfinite(adj):
        assert abs(.5*size@np.linalg.solve(corr,size)-adj)<1.e-5*max(1.,adj)
    extra = beta*len({j for j in pos if j>b})
    return total+extra-exact,total+extra-adj


def refit(s,candidates):
    """Use the independent two-meter dual formula on the changed columns.

    The dual bound itself does not require a bound on the number of
    lost labels. Here we supply its column indices explicitly.
    """
    pending = list(candidates)
    candidates.clear()
    for z in range(0,len(pending),80):
        todo = pending[z:z+80]
        width = len(s.order)+3
        offered = ordered(frozenset.union(*todo)-s.y)
        if not offered:
            selected = todo
        else:
            _,_,data = ball.system(s.inp[0],s.system,s.order,offered)
            index = {g:i for i,g in enumerate(offered)}
            d = np.zeros((len(todo),width),dtype=np.int32)
            a = np.zeros_like(d)
            lost = np.zeros(len(d),dtype=np.int32)
            added = np.zeros_like(lost)
            for i,t in enumerate(todo):
                delete = [s.old[g] for g in s.y-t]
                gain = [index[g] for g in t-s.y]
                lost[i],added[i] = len(delete),len(gain)
                d[i,:len(delete)] = delete
                a[i,:len(gain)] = gain
            lb = ball.lower_bounds(d,a,lost,added,s.price,s.best,*data)
            assert not np.isnan(lb).any()
            selected = [t for t,b in zip(todo,lb,strict=True) if b<=s.best+PAD]
            s.failed += int(np.isneginf(lb).sum())
        s.second += len(todo)
        if not selected:
            continue
        assert all(valid(t) for t in selected)
        results = score_moves(s.inp,s.y,s.frame,selected)
        for t,(val,err,_) in results.items():
            delta = val-s.base
            s.fits += 1
            s.gap = max(s.gap,err+s.frame.gap)
            if delta<s.best:
                s.best = delta
                s.leader = t


def verify(s,c,p,arcs,pairs,recheck):
    n = len(c.rule)
    rng = np.random.default_rng(sum(c.ids))
    tests = set(map(tuple,rng.integers(n,size=(12,3))))
    tests.update([(0,0,0),(1,1,1),(n-1,n-1,n-1),(c.b+1,)*3])
    tests.update(recheck[:6])
    todo = {}
    remaining = set(recheck)
    choices = np.array(list(tests),dtype=np.int64)
    _,strong = joint(choices,c.paths_array,c.lengths,c.b,p.z,p.scale.ravel(),p.h,p.K,p.P,p.t,p.V,
                     p.constant,s.price,s.best+SCREEN)
    for pos,refined in zip(tests,strong,strict=True):
        lb,weak = direct(p,arcs,pairs,s.price,c.b,pos)
        if pos not in remaining:
            assert weak>s.best+SCREEN-1.e-7
        for t in lifts(c,pos):
            assert valid(t)
            assert frozenset(g-set(c.ids) for g in t if len(g-set(c.ids))>1)==frozenset(c.at[:c.b])
            todo[t] = max(lb,refined)
    for t,(q,err,_) in score_moves(s.inp,s.y,s.frame,list(todo)).items():
        assert todo[t]<q-s.base+err+PAD
        s.gap = max(s.gap,err+s.frame.gap)
    s.audit += len(todo)


def prepare(inp,record):
    y = inp[3]
    m = inp[0]
    n = m.n
    v = frozenset(range(n))
    assert max(map(len,y))<n-3
    base,frame = scores.fit(*inp,y)
    assert base["gap"]<PAD
    order = ordered(y)
    fam = order+[frozenset([i]) for i in range(n)]+[v]
    system = ball.old_system(inp,frame,fam)
    dual = dict(zip(frame.family,np.maximum(-frame.x.T@frame.r,0.).reshape(2,-1).T,strict=True))
    leader = y-frozenset(map(frozenset,record["dropped"]))|frozenset(map(frozenset,record["added"]))
    assert abs(scores.fit(*inp,leader)[0]["score"]-base["score"]-record["radius_two"])<PAD
    assert n-kept(leader,y,v)<=2
    return SimpleNamespace(inp=inp,v=v,y=y,n=n,price=math.log(m.N)-1.96,base=base["score"],frame=frame,
        dual=dual,order=order,old={g:i for i,g in enumerate(order)},system=system,
        powers=[2.*b.T/math.sqrt(m.sigma2) for b in (m.Pt,m.Qt)],obs=inp[1][0].reshape(m.Yt.shape),
        best=record["radius_two"],leader=leader,gap=frame.gap,audit=0,second=0,fits=0,failed=0)


def assess(inp,r,sample=None):
    s = prepare(inp,r)
    total = sites = unresolved = refined = expanded = early = checked = 0
    null = ridged = 0
    largest = 0.
    work = list(combinations(range(s.n),3))
    if sample:
        step = max(1,len(work)//sample)
        work = work[::step][:sample]
        # Exercise zero powers in the small arithmetic check.
        test = [(0,48,58),(36,37,38),(2,42,58),(3,12,38)]
        work += [t for t in test if max(t)<s.n and t not in work]
    todo = set()
    start = time.perf_counter()
    for j,ids in enumerate(work):
        c = structure(s.n,s.y,ids)
        p = project(s,c)
        arcs = ports(c,p)
        null += int(p.null>0)
        ridged += int(p.deduction>0.)
        largest = max(largest,p.deduction)
        pairs = [pair_data(p,a,b) for a,b in combinations(arcs,2)]
        remaining,fast = cover(p.constant,s.price,c.b,*(a.arc for a in arcs),*pairs,s.best+SCREEN)
        assert all(np.isfinite(a.arc).all() for a in arcs)
        if j<2 or j%1500==0 or (sample and j%40==0):
            verify(s,c,p,arcs,pairs,remaining)
        passed = refine_positions(c,p,remaining,s.price,s.best+SCREEN)
        refined += len(passed)
        for pos in passed:
            for t in lifts(c,pos):
                expanded += 1
                if t!=s.y:
                    todo.add(t)
        if len(todo)>=320:
            refit(s,todo)
        total += count(s.n-3,c.b,3)
        sites += len(c.rule)**3
        early += fast
        unresolved += len(remaining)
        checked += 1
        if (j+1)%4000==0:
            print("triple",r["case"],j+1,len(work),round(time.perf_counter()-start,1),
                  s.second,s.fits,round(s.best,5),flush=True)
    refit(s,todo)
    direct_score = scores.fit(*inp,s.leader)[0]
    loss = s.n-kept(s.leader,s.y,s.v)
    assert s.gap<PAD and abs(direct_score["score"]-s.base-s.best)<PAD
    assert loss<=3 and s.best<=r["radius_two"]+PAD
    if sample is None:
        assert checked==math.comb(s.n,3)
    return dict(case=r["case"],digest=r["digest"],n=s.n,sample=sample,triples=checked,
                null=null,ridged=ridged,largest=largest,completions=total,positions=sites,early=early,surviving=unresolved,refined=refined,expanded=expanded,
                second=s.second,refits=s.fits,failed=s.failed,audit=s.audit,max_gap=s.gap,loss=loss,
                radius_three=s.best,witness=r["witness"],separation=s.best-r["witness"],
                added=pruning.supports(s.leader-s.y),dropped=pruning.supports(s.y-s.leader),
                seconds=time.perf_counter()-start)


def worker(args):
    entry,r,sample = args
    f = feeder(entry)
    obs,*detail = passive.history(f)
    assert scores.obs_hash(obs)==r["digest"]
    inp,_ = passive.prep(f,obs,*detail)
    return assess(inp,r,sample)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("data-root","balls","output"):
        parser.add_argument("--"+k,type=Path,required=True)
    parser.add_argument("--sample",type=int)
    parser.add_argument("--progress",type=Path)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    for path in (args.output,args.progress):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    earlier = json.loads(args.balls.read_bytes())
    assert earlier["script_sha256"]==pruning.sha(ball.__file__) and earlier["sample"] is None
    focus = {r["case"]:r for r in earlier["cases"] if r["separation"]>PAD}
    tests = small()
    print("small",tests,flush=True)
    tasks = []
    for days in (6,8):
        for _,entry in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(entry)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            if key in focus:
                tasks.append((entry,focus.pop(key),args.sample))
    assert not focus and len(tasks)==21
    tasks.sort(key=lambda job:-job[1]["n"])
    start = time.perf_counter()
    result = {}

    def save(item):
        print("complete",item["case"],"time",round(item["seconds"],2),"expanded",item["expanded"],
              "second",item["second"],"audit",item["audit"],"gap",item["max_gap"],
              "best",item["radius_three"],"sep",item["separation"],flush=True)
        if args.progress:
            with args.progress.open("a",encoding="utf8") as f:
                print(json.dumps(item,default=lambda a:a.item(),allow_nan=False),file=f)
        result[item["case"]] = item

    if args.workers==1:
        for job in tasks:
            save(worker(job))
    else:
        with ProcessPoolExecutor(max_workers=args.workers,initializer=initialise_inputs,
                                 initargs=(args.data_root,)) as pool:
            futures = {pool.submit(worker,job):job[1]["case"] for job in tasks}
            failed = []
            for task in as_completed(futures):
                try:
                    save(task.result())
                except Exception as error:
                    print("failed",futures[task],repr(error),flush=True)
                    failed.append(error)
            if failed:
                raise failed[0]
    assert len(result)==len(tasks)
    out = [result[r["case"]] for _,r,_ in tasks]
    data = dict(cases=out,sample=args.sample,small=tests,seconds=time.perf_counter()-start,
                balls_sha256=pruning.sha(args.balls),script_sha256=pruning.sha(__file__),
                workers=args.workers,numpy=np.__version__,numba=numba.__version__)
    with args.output.open("x",encoding="utf8") as f:
        json.dump(data,f,default=lambda a:a.item(),allow_nan=False)


if __name__ == "__main__":
    main()
