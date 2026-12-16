"""Which profitable parent substitutions can be detected without refitting?

Requires check_all_releases.py and check_release_directions.py. From topology_study:
  python -B paper/check_scalar_coverage.py --data-root ROOT --replacements FILE --repeated FILE --directions FILE --output new.json

Both a shared and an independent nonnegative multiplier of the old
impedance vector are feasible. Thus the original full-fit exclusion
already excludes every cheaper restricted replacement. Evaluate all
remaining candidates with a two-dimensional Gram table. Check every case
with any possible saving, not only the ones found by the eigenvector.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path

import numpy as np

import check_all_releases as full
from check_cabinet_derivations import feeder, initialise_inputs, ordered, rows, tree
import check_fixed_scores as scores
import check_passive_replication as passive
import check_reference_pruning as pruning
import check_release_directions as directions
import check_repeated_split as repeat

PAD = 1.e-5


def price(model,fr,node,proposal,old):
    parent = frozenset(node["parent"])
    v = directions.columns(model,parent)
    a = fr.theta.reshape(2,-1)[:,fr.family.index(parent)]
    target = fr.r+v@a
    limit = 1./max(a)
    assert max(a)>0.
    hurdle = .5*((target@target)-(fr.r@fr.r))+fr.gap
    beta = math.log(model.N)-1.96
    offers = [list(map(frozenset,q["groups"])) for q in node["hits"]]
    groups = ordered({g for pair in offers for g in pair})
    first = [x[0] for x in offers]
    second = [x[1] if len(x)==2 else frozenset() for x in offers]
    groups.append(frozenset())
    idx = {g:i for i,g in enumerate(groups)}
    # Only the two inner products in the original fitted direction are needed.
    z = np.zeros((len(groups),model.n))
    for i,g in enumerate(groups):
        z[i,list(g)] = 1.
    w = z-model.gamma*z.mean(1,keepdims=True)
    p = (z@(model.Pt*a[0]+model.Qt*a[1]).T)*(2./math.sqrt(model.sigma2))
    h = np.einsum("ji,ji->j",w@target.reshape(model.Yt.shape).T,p)
    norm = np.sum(w*w,1)*np.sum(p*p,1)
    l = np.array([idx[g] for g in first])
    r = np.array([idx[g] for g in second])
    kernel = np.zeros((len(l),2,2))
    kernel[:,0,0] = norm[l]
    kernel[:,1,1] = norm[r]
    cross = np.einsum("ji,ji->j",w[l],w[r])*np.einsum("ji,ji->j",p[l],p[r])
    kernel[:,0,1] = kernel[:,1,0] = cross
    gradient = np.column_stack((h[l],h[r]))
    length = kernel.sum((1,2))
    slope = gradient.sum(1)
    charge = hurdle+(r!=idx[frozenset()])*beta
    q = np.clip(slope/np.where(length>0.,length,1.),0.,limit)
    shared = q*(slope-.5*q*length)-charge
    _,value,err = scores.rectangle(kernel*limit**2,gradient*limit)
    separate = value-charge
    assert np.all(shared<=separate+err+PAD)
    assert np.all(separate<=np.array([x["gain"] for x in node["hits"]])+PAD)
    assert np.all(np.abs(shared)>1.e-6)
    assert np.all(np.abs(separate)>err+1.e-6)
    signs = {tree(q["groups"]) for q in proposal["trials"]}
    tiers = Counter()
    best = {}
    for j,(g,t) in enumerate(zip(offers,node["hits"],strict=True)):
        if len(g)==1:
            kind = "single"
        elif t["nested"]:
            kind = "nested"
        elif g[0]|g[1]==parent:
            kind = "partition"
        else:
            kind = "partial"
        signed = frozenset(g) in signs
        if kind=="partition":
            assert signed==t.get("sign",False)
        if kind=="partition" and signed:
            other, = [s for s in old if s["parent"]==node["parent"]]
            assert abs(shared[j]-other["scalar"])<PAD
            assert abs(separate[j]-other["scaled"])<PAD
        for method,saving in (("full",t["gain"]),("scalar",shared[j]),("scaled",separate[j])):
            if saving<=0.:
                continue
            for family in [kind,"any"]+(["sign"] if signed else []):
                label = method+"_"+family
                tiers[label] += 1
                if label not in best or best[label]["saving"]<saving:
                    best[label] = dict(saving=saving, kept=t["kept"], groups=t["groups"],kind=kind,
                                       amount=q[j], full=t["gain"], scalar=shared[j], scaled=separate[j])
    return dict(parent=sorted(parent),d=node["d"],counts=dict(tiers),best=best,
                min_abs=np.min(abs(shared)),max_gap=np.max(err), largest_scalar=np.max(shared))


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    modules = dict(replacements=full,repeated=repeat,directions=directions)
    for key in ["data-root","output",*modules]:
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    tables, hashes = {},{}
    for key,program in modules.items():
        path = getattr(args,key)
        data = json.loads(path.read_bytes())
        assert data["script_sha256"]==pruning.sha(program.__file__)
        tables[key] = {r["case"]:r for r in data["cases"]}
        assert len(tables[key])==192
        hashes[key+"_sha256"] = pruning.sha(path)
    out = []
    for days in (6,8):
        for _,entry in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(entry)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            ref,prop,original = [tables[k].pop(key) for k in modules]
            assert ref["digest"]==prop["digest"]==original["digest"]
            use = [node for node in ref["xd"]["nodes"] if node["hits"]]
            summary = dict(case=key,n=f.n,seed=f.seed,kept=ref["kept"],nodes=[])
            out.append(summary)
            if not use:
                continue
            obs,*detail = passive.history(f)
            assert ref["digest"]==scores.obs_hash(obs)
            inp,_ = passive.prep(f,obs,*detail)
            x = tree(entry["arms"]["XD"]["tree"])
            base,fr = scores.fit(*inp,x)
            assert abs(base["score"]-ref["xd"]["raw"])<PAD
            for node in use:
                sign, = [a for a in prop["nodes"] if a["parent"]==node["parent"]]
                item = price(inp[0],fr,node,sign,original["tests"])
                print(key,node["d"],len(node["hits"]),item["counts"].get("scalar_any",0),flush=True)
                summary["nodes"].append(item)
    assert all(not t for t in tables.values())
    data = dict(cases=out,script_sha256=pruning.sha(__file__),**hashes)
    with args.output.open("x",encoding="utf8") as s:
        json.dump(data,s,default=lambda z:z.item(),allow_nan=False)


if __name__ == "__main__":
    main()
