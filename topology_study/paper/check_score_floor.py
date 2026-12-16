"""Compare global score minimisation and agreement on fixed passive records.

From topology_study. Use --triples only after the full three-meter check.
  python -B paper/check_score_floor.py --data-root ROOT --limits FILE \
    --pruning FILE --prices FILE --lines FILE --balls FILE --remaining FILE \
    --far FILE [--triples FILE] --output new.json

Join by case and observation hash. Reconstruct and refit the trees which
give the feasible upper bounds, the recorded XD estimates and the leaders
in the checked balls. Lower bounds rely on the separate covering checks.
This never runs the estimator. A lower bound on loss does not assert that
any global solution attains it. Scores are in H units before width pricing.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np

from check_cabinet_derivations import feeder, initialise_inputs, kept, rows, tree, valid
import check_fixed_scores as scores
import check_one_meter_prices as prices
import check_passive_replication as passive
import check_price_limits as limits
import check_reference_lines as lines
import check_reference_pruning as pruning
import check_remaining_balls as remaining
import check_three_meter_ball as triples
import check_two_line_witnesses as far
import check_two_meter_ball as balls

PAD = 1.e-5


def index(items):
    out = {x["case"]:x for x in items}
    assert len(items)==len(out)
    return out


def read_inputs(args,modules):
    inputs,hashes = {},{}
    for k,m in modules.items():
        p = getattr(args,k)
        data = json.loads(p.read_bytes())
        assert data["script_sha256"]==pruning.sha(m.__file__),k
        assert data.get("sample") is None
        inputs[k] = data
        hashes[k] = pruning.sha(p)
    for k in ("pruning","prices","lines"):
        assert inputs["limits"][k+"_sha256"]==hashes[k]
    for k in ("balls","remaining","far"):
        assert inputs[k]["limits_sha256"]==hashes["limits"]
    assert inputs["remaining"]["ball_sha256"]==inputs["balls"]["script_sha256"]
    if "triples" in inputs:
        assert inputs["triples"]["balls_sha256"]==hashes["balls"]
    source = {k:index(d["cases"]) for k,d in inputs.items()}
    ref = source["limits"]
    for k in ("pruning","prices","lines","far"):
        assert len(ref)==96 and set(source[k])==set(ref)
    base = source["balls"]
    other = source["remaining"]
    assert len(base)==24 and set(other)==set(ref)-set(base)
    source["both"] = {**base,**other}
    if "triples" in inputs:
        assert set(source["triples"])=={k for k,z in base.items() if z["separation"]>PAD}
        assert len(source["triples"])==21
    for rows0 in source.values():
        for key,r in rows0.items():
            assert r["digest"]==ref[key]["digest"]
            assert r["n"]==ref[key]["n"]
    return source,hashes


def rebuild(y,r,dropped,added="added"):
    a,b = tree(r[dropped]),tree(r[added])
    assert a<=y and not (b&y)
    return (y-a)|b


def compare(inp,xd,src,key):
    m = inp[0]
    n = m.n
    y = inp[3]
    v = frozenset(range(n))
    ref = src["limits"][key]
    base = src["pruning"][key]
    best = src["prices"][key]["states"][0]["best"]
    changes = src["lines"][key]
    pair = src["both"][key]
    control = src["far"][key]
    assert ref["n"]==n and ref["optional"]==len(y)
    assert pair["pairs"]==math.comb(n,2)
    assert pair["first_omitted"]>pair["radius_two"]+PAD and pair["max_gap"]<PAD
    assert best["lower_bound"]>best["delta"]-PAD
    assert abs(pair["witness"]-min(q for _,q in ref["extended"]))<PAD
    assert control["beating"]==0 and abs(control["start"]-min(0.,pair["witness"]))<PAD
    # Exhibit a feasible support for the reported witness, independently
    # of the size of the family from which it came.
    t1 = rebuild(y,best,"removed")
    contenders = [(best["delta"],t1)]
    for p in base["certificate"]:
        contenders.append((p["cost"],y-{frozenset(p["line"])}))
    for a in changes["additions"]:
        contenders.append((a["delta"],y|{frozenset(a["chosen"])}))
    for a in changes["swaps"]:
        t = (y-{frozenset(a["removed"])})|{frozenset(a["chosen"])}
        contenders.append((a["delta"],t))
    for p in [base["pruned"]["final"]]+[k["assessed"]for k in base["estimates"].values()]:
        if p["added"] or p["missing"]:
            contenders.append((p["delta"],rebuild(y,p,"missing")))
    w,t = min(contenders,key=lambda p:p[0])
    assert abs(w-pair["witness"])<PAD
    xd_info = base["estimates"]["XD"]["assessed"]
    assert rebuild(y,xd_info,"missing")==xd
    leaders = [(0.,y),(min(0.,best["delta"]),y if best["delta"]>=0. else t1),
               (pair["radius_two"],rebuild(y,pair,"dropped"))]
    assert abs(leaders[1][0]-pair["radius_one"])<PAD
    r = src.get("triples",{}).get(key)
    if r:
        assert r["triples"]==math.comb(n,3) and r["sample"] is None
        assert r["max_gap"]<PAD and abs(r["witness"]-w)<PAD
        leaders.append((r["radius_three"],rebuild(y,r,"dropped")))
    cache = {}

    def fit(family):
        if family not in cache:
            assert valid(family) and all(1<len(g)<n for g in family)
            q = scores.fit(*inp,family)[0]
            loss = n-kept(family,y,v)
            assert q["gap"]<PAD/10.
            cache[family] = (q["score"],q["gap"],loss)
        return cache[family]

    price = fit(y)[0]
    for j,(cost,T) in enumerate(leaders):
        result,gap,actual = fit(T)
        assert actual<=j and abs(result-price-cost)<PAD/10.
        if j:
            assert cost<=leaders[j-1][0]+PAD
    upper,feasible = min(leaders+[(w,t)],key=lambda p:p[0])
    assert abs(fit(t)[0]-price-w)<PAD/10.
    assert abs(fit(feasible)[0]-price-upper)<PAD/10.
    xd_score,_,xd_loss = fit(xd)
    assert abs(xd_score-price-xd_info["delta"])<PAD/10.
    assert n-xd_loss==xd_info["kept"] and (xd_loss==0)==ref["exact"]
    costs = [float(cost) for cost,_ in leaders]
    margins = [max(0.,a-upper) for a in costs]
    assert all(z<1.e-7 or z>PAD for z in margins)
    loss = sum(z>PAD for z in margins)
    assert loss<=fit(feasible)[2] and xd_score>=price+upper-PAD
    return dict(case=key,digest=ref["digest"],hours=ref["hours"],n=n,
                minima=costs,upper=upper,margins=margins,loss=loss,
                deleted=pruning.supports(y-feasible),added=pruning.supports(feasible-y),
                witness_loss=fit(feasible)[2],xd=xd_loss,xd_cost=xd_score-price,
                max_gap=max(q[1] for q in cache.values()),refits=len(cache))

def required_cost(records,D,E,guard):
    """Lower bound on total regret at loss <=D with >=E exact inputs.

    Truncate a loss r to R_i+1, charging zero for larger unchecked losses.
    Cap the number of exact inputs at E. Closed ties retain the reference.
    """
    dp = np.full((E+1,D+1),np.inf)
    dp[0,0] = 0.
    for q in records:
        other = np.full_like(dp,np.inf)
        items = [max(0.,g-guard) for g in q["margins"]]+[0.]
        for r,cost in enumerate(items):
            if r>D:
                break
            if r==0:
                np.minimum(other[E],dp[E]+cost,out=other[E])
                if E:
                    np.minimum(other[1:],dp[:-1]+cost,out=other[1:])
            else:
                np.minimum(other[:,r:],dp[:,:-r]+cost,out=other[:,r:])
        dp = other
    return float(dp[E].min())


def summary(records):
    count = len(records)
    exact = sum(q["xd"]==0 for q in records)
    lost = sum(q["xd"]for q in records)
    layers = []
    for r in range(4):
        layers.append(sum(len(q["margins"])>r and q["margins"][r]>PAD for q in records))
    assert sum(layers)==sum(q["loss"]for q in records)
    dif = [q["loss"]-q["xd"]for q in records]
    return dict(cases=count,n=sum(q["n"]for q in records),exact=exact,xd_loss=lost,
                exclusions=layers,exact_ceiling=count-layers[0],loss_floor=sum(layers),
                strict_worse=sum(x>0 for x in dif),could_improve=sum(x<0 for x in dif),
                required_increase=sum(max(0,x)for x in dif),possible_decrease=sum(max(0,-x) for x in dif),
                from_exact=sum(q["loss"] for q in records if q["xd"]==0))


def aggregate(out):
    total = summary(out)
    assert total["exact"]==66 and total["xd_loss"]==92 and total["n"]==5976
    assert total["exclusions"][:3]==[36,25,21]
    exact = sorted(q["margins"][0] for q in out)
    margins = sorted([g for q in out for g in q["margins"] if g>PAD],reverse=True)
    assert len(margins)==total["loss_floor"]
    assert len({q["digest"]for q in out})==len(out)==96
    detail = {}
    for key in ("hours","n"):
        detail[key] = {int(z):summary([q for q in out if q[key]==z])for z in sorted({q[key]for q in out})}
    all_radii = {}
    for t in (0.,.09,.1,.2,.3,.4,.5,1.,2.,4.6):
        all_radii[t] = [sum(z>t+PAD for z in margins),sum(z<=t+PAD for z in exact)]
    result = dict(total=total,by=detail,tolerances=all_radii,
                  min_exclusion=margins[-1],gap_for_66=exact[65],
                  gap_for_92=margins[92] if len(margins)>=93 else 0.,
                  max_gap=max(q["max_gap"] for q in out),refits=sum(q["refits"] for q in out))
    for pad in (0.,PAD):
        req = dict(meters=required_cost(out,92,0,pad),both=required_cost(out,92,66,pad),
                   exact=sum(max(0.,p-pad) for p in exact[:66]),
                   per_input=sum(max(0.,(q["margins"]+[0.])[min(q["xd"],len(q["margins"]))]-pad)
                                 for q in out))
        assert abs(req["exact"]-required_cost(out,96*4,66,pad))<1.e-6
        assert req["both"]>=max(req["meters"],req["exact"])-PAD
        assert req["per_input"]>=req["both"]-PAD
        result["guarded" if pad else "cost"] = req
    return result


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    modules = dict(pruning=pruning,prices=prices,lines=lines,limits=limits,balls=balls,
                   remaining=remaining,far=far)
    for k in list(modules)+["data-root","output"]:
        parser.add_argument("--"+k,type=Path,required=True)
    parser.add_argument("--triples",type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    if args.triples:
        modules["triples"] = triples
    initialise_inputs(args.data_root)
    source,hashes = read_inputs(args,modules)
    out = []
    for days in (6,8):
        for _,entry in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(entry)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            if key not in source["limits"]:
                continue
            obs,*detail = passive.history(f)
            assert scores.obs_hash(obs)==source["limits"][key]["digest"]
            inp,_ = passive.prep(f,obs,*detail)
            xd = tree(entry["arms"]["XD"]["tree"])
            row = compare(inp,xd,source,key)
            out.append(row)
            if len(out)%16==0:
                print(len(out),"inputs verified",flush=True)
    assert len(out)==96 and len(index(out))==96
    info = aggregate(out)
    print(info["total"],info["cost"],info["guarded"],flush=True)
    result = dict(cases=out,summary=info,inputs=hashes,script_sha256=pruning.sha(__file__))
    with args.output.open("x",encoding="utf8") as f:
        json.dump(result,f,default=lambda x:x.item(),allow_nan=False)


if __name__=="__main__":
    main()
