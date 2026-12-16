"""Check parent replacement with no old-line refit, on fixed delivered trees.

From topology_study after check_repeated_split.py:
  python -B paper/check_release_directions.py --data-root ROOT --repeated FILE --output new.json

Compare a unit transfer, one scalar shared by the two proposed groups,
two independent nonnegative scalars, a free impedance pair on each side
and the old full refit. Each comparison removes the old parent. The
parameter boxes are the original ones. A failed bound can miss a gain.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path

import numpy as np

from check_cabinet_derivations import feeder, initialise_inputs, rows, tree
import check_fixed_scores as scores
from check_local_gaps import score_moves
import check_passive_replication as passive
import check_reference_pruning as pruning
import check_repeated_split as repeated
import check_residual_split as spectral


def columns(m, group):
    z = np.zeros(m.n)
    z[list(group)] = 1.
    w = z-m.gamma*z.mean()
    power = np.column_stack([p@z for p in (m.Pt,m.Qt)])*(2./math.sqrt(m.sigma2))
    return (power[:,None,:]*w[None,:,None]).reshape(m.N,2)


def compare(model, fr, parent, groups, a, beta):
    # Only the old residual and the column block at one junction are used.
    th = fr.theta.reshape(2,-1)[:,fr.family.index(parent)]
    assert np.max(abs(th-np.asarray(a["theta"])))<1.e-8
    original = columns(model,parent)
    old = original@th
    pair = [columns(model,t) for t in groups]
    assert len(pair)==2 and set.union(*map(set,groups))==parent
    matrix = np.column_stack(pair)
    target = fr.r+old
    direction = np.column_stack([q@th for q in pair])
    u = direction.sum(1)
    change = 2*u-old
    assert max(th)>0. and a["feasible"] and max(th)<=.5
    unit = fr.r@change-.5*(change@change)-fr.gap
    assert abs(unit-a["twice"])<1.e-5
    limit = 1./max(th)
    amplitude = np.clip((u@target)/(u@u),0.,limit)
    scalar = unit+(amplitude-2.)*(u@(target-2*u))-.5*(amplitude-2.)**2*(u@u)
    assert abs(scalar-(.5*(fr.r@fr.r-np.linalg.norm(target-amplitude*u)**2)-fr.gap))<1.e-6
    fixed = spectral.bounded(direction*limit,target,fr,0,0.)
    free = spectral.bounded(matrix,target,fr,0,0.)
    assert unit<=scalar+1.e-6 and scalar<=fixed[1]+1.e-6 and fixed[0]<=free[1]+1.e-6
    return dict(unit=unit-beta, scalar=scalar-beta, amplitude=amplitude, scaled=fixed[0]-beta,
                sides=free[0]-beta, error=max(fixed[1]-fixed[0],free[1]-free[0]),
                length=u@u, derivative=u@(target-2*u), cap=limit)


def report(inp, x, data):
    base,frame = scores.fit(*inp,x)
    plans = {}
    for a in data["nodes"]:
        parent = frozenset(a["parent"])
        for t in a["trials"]:
            if "release" in t:
                groups = [frozenset(g) for g in t["groups"]]
                assert parent in x
                plan = (x-{parent})|set(groups)
                assert plan not in plans
                plans[plan] = (a,parent,t,groups)
    if not plans:
        return []
    fits = score_moves(inp,x,frame,list(plans))
    beta = math.log(inp[0].N)-1.96
    output = []
    for plan,(a,parent,t,groups) in plans.items():
        value,gap,_ = fits[plan]
        d = compare(inp[0],frame,parent,groups,a,beta)
        saving = base["score"]-value
        assert abs(saving-t["release"])<1.e-5
        assert d["sides"]<=saving+gap+1.e-5
        assert min(abs(d[k]) for k in ("unit","scalar","scaled","sides"))>d["error"]+1.e-5
        d.update(d=a["d"], price=a["price"], beta=beta, full=saving,
                 parent=sorted(parent), groups=t["groups"], after=t.get("replaced"),
                 min_margin=t.get("last",{}).get("margin"))
        output.append(d)
    return output


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root","repeated","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    source = json.loads(args.repeated.read_bytes())
    assert source["script_sha256"]==pruning.sha(repeated.__file__)
    old = {z["case"]:z for z in source["cases"]}
    assert len(old)==192
    out = []
    for days in (6,8):
        for _,record in sorted(rows(f"phaseM/xd_{days}d").items()):
            f = feeder(record)
            key = ("eight " if days==8 else "")+f.label.removeprefix("edp_dev_")+f" s{f.seed}"
            sample = old.pop(key)
            obs,*detail = passive.history(f)
            assert sample["digest"]==scores.obs_hash(obs)
            inp,_ = passive.prep(f,obs,*detail)
            fixed = tree(record["arms"]["XD"]["tree"])
            data = report(inp,fixed,sample)
            out.append(dict(case=key, seed=f.seed, n=f.n, kept=sample["kept"],
                            digest=sample["digest"], tests=data))
            if sample["cheaper"]:
                print(key,[(z["unit"],z["scalar"],z["scaled"],z["sides"],z["full"])
                           for z in data if z["full"]>0],flush=True)
    assert not old
    print(Counter(tuple(t[k]>0 for k in ("unit","scalar","scaled","sides","full"))
                  for r in out for t in r["tests"]))
    data = dict(cases=out,script_sha256=pruning.sha(__file__),repeated_sha256=pruning.sha(args.repeated))
    with args.output.open("x",encoding="utf8") as s:
        json.dump(data,s,default=lambda z:z.item(),allow_nan=False)


if __name__ == "__main__":
    main()
