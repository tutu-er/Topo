"""Price competing refinements with the parent either kept or removed.

Use NumPy 2.0+, SciPy and Numba. From topology_study, after
check_repeated_split.py and check_residual_split.py:
  python -B paper/check_parent_competitors.py --data-root ROOT --repeated FILE --spectral FILE --output new.json

At the observed positive replacements, hold all other lines fixed as
supports. Consider all possible sets of zero, one or two NEW proper
unions of the old children. Allow siblings, nested pairs, unassigned
children, and removal of the old parent. Refit the original coefficients.
There is no topology identification, tuning or simulation of new cases.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import time

import numba
import numpy as np

from check_cabinet_derivations import children, feeder, initialise_inputs, kept, ordered, rows, tree, valid
import check_fixed_scores as scores
import check_insertion_envelopes as ins
from check_local_gaps import score_moves
import check_one_meter_prices as prices
import check_passive_replication as passive
import check_reference_pruning as pruning
import check_repeated_split as repeat
import check_residual_split as spectral
from check_root_replacements import score_one
import check_sibling_bounds as sibling
from check_stopped_pairs import records

PAD = 1.e-5
RIDGE = 2.e-8


def moments(m, fr, kids):
    """Keep child gradients. Allow two increments per old child stem."""
    d = len(kids)
    z = np.array([[float(i in g) for i in range(m.n)] for g in kids])
    t = len(m.Pt)
    w = z-m.gamma*z.mean(1,keepdims=True)
    flow = np.stack([p@z.T for p in (m.Pt,m.Qt)],axis=-1)*(2./math.sqrt(m.sigma2))
    diag = np.einsum("ti,tij->ij",fr.r.reshape(t,m.n)@w.T,flow)
    i,j = np.triu_indices(d,1)
    edges = (1<<i)+(1<<j)
    raw = np.empty((m.N,2*len(edges)))
    for start in range(0,len(edges),12):
        a,b = i[start:start+12],j[start:start+12]
        term = (np.einsum("tij,ih->thij",flow[:,a],w[b])
                +np.einsum("tij,ih->thij",flow[:,b],w[a]))
        raw[:,2*start:2*(start+len(a))] = term.reshape(m.N,-1)
    q,_ = np.linalg.qr(fr.x[:,fr.live]/fr.l, mode="reduced")
    dual = raw-q@(q.T@raw)
    cross = fr.x.T@dual
    slack = fr.theta@cross-3.*np.minimum(cross,0.).sum(0)
    assert min(slack)>-1.e-8
    grad = (fr.r@raw+np.maximum(slack,0.)).reshape(-1,2)
    m0 = dual.T@raw
    gram = m0+m0.T-dual.T@dual
    gram = .5*(gram+gram.T)
    return diag,grad,edges,gram.reshape(len(edges),2,len(edges),2).transpose(0,2,1,3),max(slack)


def subsets(d, diag, grad, edges, kernel):
    """One vector and a two by two diagonal block for every mask."""
    size = 1<<d
    table = np.zeros((size,6))
    table[1<<np.arange(d),:2] = diag
    table[edges,:2] = grad
    np.add.at(table[:,2:],(edges[:,None]|edges[None,:]).ravel(),kernel.reshape(-1,4))
    for j in range(d):
        part = table.reshape(-1,2,1<<j,6)
        part[:,1] += part[:,0]
    g = np.ascontiguousarray(table[:,:2])
    block = table[:,2:].reshape(-1,2,2)
    block = .5*(block+block.transpose(0,2,1))+RIDGE*np.eye(2)
    return g,block


@numba.njit
def mixed(first, last, size, weight, split, tensor, linear, axis, table):
    """For fixed outer or second group B, grow the cross block in O(1) per subset.

    A is either strictly inside B, or contained in its complement and
    smaller in mask order. In the latter case A omits all bits above
    the top bit of B, so no unordered pair is visited twice.
    """
    count = np.zeros(2,dtype=np.int64)
    out = []
    for b in range(first,last):
        if weight[b]<2 or b==size-1:
            continue
        top = 1
        while top<=b:
            top *= 2
        for nested in range(2):
            pool = b if nested else (top-1)^b
            a = 0
            while a!=pool:
                a = (a-pool)&pool
                if weight[a]<2:
                    continue
                u,v,w,e = split[a,0],split[a,1],split[a,2],split[a,3]
                for k in range(4):
                    table[a,k] = table[u,k]+table[v,k]-table[w,k]+tensor[b-first,e,k]
                if a==b:
                    continue
                count[nested] += 1
                reject = True
                for k in range(4):
                    i,j = k//2,k%2
                    lower = (table[a,k] - linear[a,i]*linear[b,j]
                             + (1.-1.e-7)*axis[a,i]*axis[b,j])
                    if lower <= 0.:
                        reject = False
                        break
                if not reject:
                    out.append((a,b))
    return count,out


def tensor_for(mask, edges, kernel):
    select = ((mask[:,None]&edges)==edges).astype(float)
    return (select@kernel.transpose(1,0,2,3).reshape(len(edges),-1)).reshape(len(mask),len(edges),4)


def indices(size, edges):
    a = np.arange(size)
    u = a&-a
    v = a^u
    w = v&-v
    key = np.zeros(size,dtype=int)
    key[edges] = np.arange(len(edges))
    return np.column_stack((v,a^w,v^w,key[u|w]))


def totals(d):
    disjoint = sum(math.comb(d,j)*(2**(d-j)-(d-j)-1) for j in range(2,d-1))//2
    nested = sum(math.comb(d,j)*(2**(d-j)-2) for j in range(2,d-1))
    return [disjoint,nested]


def face(g,block,threshold):
    linear = np.maximum(g,0.)/math.sqrt(2.*threshold)
    diff = block-linear[:,:,None]*linear[:,None,:]
    axis = np.zeros_like(g)
    ok = (np.bitwise_count(np.arange(len(g)))>=2)
    ok[-1] = False
    axis[ok] = sibling.axis_bound(diff[ok])
    return linear,axis


def screen(d,edges,kernel,linear,axis):
    size = 1<<d
    weight = np.bitwise_count(np.arange(size))
    split = indices(size,edges)
    table = np.zeros((size,4))
    counts = np.zeros(2,dtype=int)
    for start in range(0,size,2048):
        last = min(size,start+2048)
        tensor = tensor_for(np.arange(start,last),edges,kernel)
        count,pairs = mixed(start,last,size,weight,split,tensor,linear,axis,table)
        counts += count
        if pairs:
            yield np.array(pairs,dtype=int)
    assert counts.tolist()==totals(d)


def check_small(d, edges, kernel, linear, axis):
    """Independent double loop and independent mixed-block calculation."""
    s = min(d,7)
    use = edges<1<<s
    result = set()
    base = kernel[use][:,use]
    for batch in screen(s,edges[use],base,linear,axis):
        result.update(map(tuple,batch))
    direct = set()
    for b in range(1,(1<<s)-1):
        if b.bit_count()<2:
            continue
        fixed = kernel[:,(edges&b)==edges].sum(1)
        for a in range(1,b):
            if a.bit_count()<2 or (a&b not in (a,0)):
                continue
            h = fixed[(edges&a)==edges].sum(0)
            lhs = h-np.outer(linear[a],linear[b])
            if (lhs+(1.-1.e-7)*np.outer(axis[a],axis[b])).min()<=0.:
                direct.add((a,b))
    assert result==direct


def upper_pairs(g,block,edges,kernel,batch):
    # A separate matrix product avoids recurrence error for survivors.
    left,right = batch.T
    l = ((left[:,None]&edges)==edges).astype(float)
    r = ((right[:,None]&edges)==edges).astype(float)
    maps = (r@kernel.transpose(1,0,2,3).reshape(len(edges),-1)).reshape(len(r),len(edges),4)
    cross = np.einsum("ij,ijk->ik",l,maps).reshape(-1,2,2)
    k = np.zeros((len(l),4,4))
    k[:,:2,:2], k[:,2:,2:] = block[left],block[right]
    k[:,:2,2:], k[:,2:,:2] = cross,cross.transpose(0,2,1)
    c = np.column_stack([g[left],g[right]])
    assert np.isfinite(k).all() and np.isfinite(c).all()
    ok = np.linalg.eigvalsh(k)[:,0]>1.e-6
    result = np.full(len(k),np.inf)
    if ok.any():
        result[ok] = sibling.four_box(c[ok],k[ok])
    return result


def candidates(inp,x,fr,kids,cut):
    d = len(kids)
    stats = dict(cut=cut, counts=totals(d), after_cross=[0,0])
    if d<=8:
        all_pairs = [(a,b) for b in range(1,(1<<d)-1) if b.bit_count()>=2
                     for a in range(1,b) if a.bit_count()>=2 and (a&b) in (0,a)]
        assert len(all_pairs)==sum(totals(d))
        return {frozenset(ins.sets_of(kids,[a,b])):np.inf for a,b in all_pairs},stats
    diag,grad,edges,kernel,slack = moments(inp[0],fr,kids)
    g,block = subsets(d,diag,grad,edges,kernel)
    # A ridge of r on four coefficients costs at most 2r in the score.
    threshold = cut-fr.gap-2*RIDGE-PAD
    linear,axis = face(g,block,threshold)
    check_small(d,edges,kernel,linear,axis)
    stats.update(slack=slack, min_axis=axis[axis>0].min())
    plans = {}
    for batch in screen(d,edges,kernel,linear,axis):
        n_nested = int(np.count_nonzero(batch[:,0]&batch[:,1]))
        stats["after_cross"][0] += len(batch)-n_nested
        stats["after_cross"][1] += n_nested
        for j in range(0,len(batch),2048):
            part = batch[j:j+2048]
            upper = upper_pairs(g,block,edges,kernel,part)+fr.gap+2*RIDGE
            for ii in np.flatnonzero(upper>=cut-PAD):
                pair = frozenset(ins.sets_of(kids,part[ii]))
                assert len(pair)==2 and valid(x|pair) and pair not in plans
                plans[pair] = upper[ii]
    return plans,stats


def characterize(inp,x,parent,kids,chosen,base,fr,G):
    n = inp[0].n
    y,v = inp[3],frozenset(range(n))
    beta = math.log(inp[0].N)-1.96
    price = scores.entry_cost(inp[0],len(kids))-5.e-8*inp[0].N
    r = x-{parent}
    def direct(t):
        return scores.fit(*inp,t)[0]["score"]
    actual = base["score"]
    alone = actual-direct(r)
    keep = actual-direct(x|chosen)
    drop = actual-direct(r|chosen)
    if G is not None:
        assert abs(G-drop)<PAD
    # Any release with as much gain needs at least drop+beta raw
    # with the parent in. We also check whether a nested pair pays.
    cut = min(drop+beta,keep+2*beta,2*price)-.01
    assert cut>0.
    plans,stats = candidates(inp,x,fr,kids,cut)
    assert chosen in plans
    universe = list(plans)
    single_bound = None
    if len(kids)<=8:
        singles = [frozenset({h}) for h in ins.sets_of(
            kids,[m for m in range(1,(1<<len(kids))-1) if m.bit_count()>=2])]
        universe += singles
    else:
        single = score_one(inp,x,fr,kids)
        single_bound = single["upper"]
        assert single_bound < drop-PAD
    test = []
    for j in range(0,len(universe),64):
        batch = universe[j:j+64]
        fits = score_moves(inp,x,fr,[q|u for u in batch for q in (x,r)])
        for u in batch:
            a,b = fits[x|u],fits[r|u]
            raw = actual-a[0]+len(u)*beta
            released = actual-b[0]
            cost = b[0]-a[0]+beta
            assert abs(released-(raw-cost-(len(u)-1)*beta))<PAD
            assert cost>=-PAD and max(a[1],b[1],fr.gap)<PAD
            if len(u)==2:
                assert raw<=plans[u]+PAD
            test.append(dict(groups=pruning.supports(u), kept=kept(x|u,y,v),
                             replaced=kept(r|u,y,v), full=raw, residual_cost=cost,
                             removed=released, additional=actual-a[0], exact=r|u==y,
                             nested=len(u)==2 and bool(frozenset.intersection(*u))))
    pairs = [q for q in test if len(q["groups"])==2]
    original, = [t for t in pairs if tree(t["groups"])==chosen]
    assert abs(original["removed"]-drop)<PAD
    top = max(pairs,key=lambda a:a["full"])
    saved = max(pairs,key=lambda a:a["removed"])
    with_one = [q for q in test if len(q["groups"])==1]
    if with_one:
        single_bound = max(q["removed"] for q in with_one)
    old_bound = max([cut]+[t["full"] for t in pairs if t!=top])
    new_bound = max([0.,alone,cut-beta,single_bound]+[t["removed"] for t in test if t!=saved])
    assert top["full"]>old_bound+PAD and saved["removed"]>new_bound+PAD
    for item in (top,saved):
        u = tree(item["groups"])
        assert abs(direct(x|u)+item["additional"]-actual)<PAD
        assert abs(direct(r|u)+item["removed"]-actual)<PAD
        item.update(margin=prices.deletion_margins(inp,v,r|u)[0]["margin"])
    if with_one:
        single_bound = max(q["full"] for q in with_one)
    no_nested = max([cut]+[t["full"] for t in pairs if t["nested"]])
    stats.update(refits=len(pairs),nested_refits=sum(t["nested"] for t in pairs),
                 nested_above=sum(t["nested"] and t["full"]>2*price for t in pairs))
    true_pair = y-r
    truth = next((q for q in pairs if tree(q["groups"])==true_pair and q["exact"]),None)
    return dict(d=len(kids),parent=sorted(parent),beta=beta,price=price,
                before=kept(x,y,v),delete=alone, single_upper=single_bound,
                nested_upper=no_nested, original=original, retain=top, release=saved,
                next_raw=old_bound,next_remove=new_bound,truth=truth,stats=stats,
                paid=sum(t["full"]>2*price for t in pairs))


def examples(recent, earlier):
    fixed = {r["case"]:r for r in recent["cases"] if r["cheaper"]>0}
    targets = []
    for days in (6,8):
        for _,record in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(record)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            if key in fixed:
                row = fixed.pop(key)
                x = tree(record["arms"]["XD"]["tree"])
                for a in row["nodes"]:
                    for t in a["trials"]:
                        if t.get("release",0.)>0.:
                            targets.append((key,f,x,row["digest"],a,t,t["release"]))
    assert not fixed
    # The unique paying pair inside a non-root line at an earlier XD stop.
    old_index = {r["case"]:r for r in earlier["cases"]}
    for f,arm,_,_ in records():
        key = ("eight " if f.hours==192 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
        row = old_index.pop(key)
        x = scores.check_last(arm,frozenset(range(f.n)))[0]
        for a in row["tests"][row["arms"]["XD"]]["nodes"]:
            if len(a["parent"])==f.n:
                continue
            for t in a["trials"]:
                if t["count"]==2 and t["full"][0]>0.:
                    targets.append(("prior "+key,f,x,row["digest"],a,t,None))
    assert len(targets)==5 and not old_index
    return sorted(targets,key=lambda z:z[4]["d"])


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","spectral","repeated","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--progress",type=Path)
    args = parser.parse_args()
    for path in (args.output,args.progress):
        if path and path.exists():
            raise FileExistsError(path)
    initialise_inputs(args.data_root)
    recent = json.loads(args.repeated.read_bytes())
    earlier = json.loads(args.spectral.read_bytes())
    assert recent["script_sha256"]==pruning.sha(repeat.__file__)
    assert earlier["script_sha256"]==pruning.sha(spectral.__file__)
    start = time.perf_counter()
    results = []
    for key,f,x,digest,a,t,cost in examples(recent,earlier):
        print(key,a["d"],flush=True)
        obs,*detail = passive.history(f)
        assert scores.obs_hash(obs)==digest
        inp,_ = passive.prep(f,obs,*detail)
        base,fr = scores.fit(*inp,x)
        node = frozenset(a["parent"])
        kids = children(x,frozenset(range(f.n)))[node]
        item = characterize(inp,x,node,kids,tree(t["groups"]),base,fr,cost)
        assert abs(item["original"]["full"]-2*a["price"]-t["full"][0])<PAD
        item.update(case=key,digest=digest)
        results.append(item)
        if args.progress:
            with args.progress.open("a",encoding="utf8") as s:
                print(json.dumps(item,default=lambda z:z.item(),allow_nan=False),file=s)
        print(key,item["stats"],item["release"]["removed"],item["release"]["replaced"],
              round(time.perf_counter()-start,1),flush=True)
    final = dict(cases=results,seconds=time.perf_counter()-start,script_sha256=pruning.sha(__file__),
                 repeated_sha256=pruning.sha(args.repeated),spectral_sha256=pruning.sha(args.spectral),
                 numba=numba.__version__,numpy=np.__version__)
    with args.output.open("x",encoding="utf8") as s:
        json.dump(final,s,default=lambda z:z.item(),allow_nan=False)


if __name__ == "__main__":
    main()
