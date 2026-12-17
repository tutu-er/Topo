"""From the locked Topo experiment to the three-lateral design and its AC check."""
from dataclasses import replace
from fractions import Fraction
from itertools import product
from math import sqrt

import numpy as np

from box_check import bounds, noon
from probe.certificates import CheckedDomain, fixed
from probe.model import (BASE, CFG, EFF, K, PS, ZBASE, boxfit, build, fit_tree,
                         make_case, topo)
from probe.replay import physical, truth_audit
from probe.screen import equipment, voltage_limits
from .model import DELTA, SIGMA, require, siblings

CONTROLS = (0,4)
READERS = (2,5)
HISTORY_SEED = 21
REPLAY_SEED = 2026121707
REPEATS = 5000
INNER = 8     # old differences in [-8,8] in units of 4 milliohms


def homes(inputs, group):
    return tuple(home for k in group for home in inputs.laterals[k])


def families(h):
    for group in siblings().groups:
        if group:
            yield fit_tree(h.model,h.inputs.laterals,homes(h.inputs,group),4)
        else:
            yield h.trees[0]


def historical(h, saved=None):
    """Certify boxes in the *projection* onto the two or three visible resistances.

    Only the trunk, C lateral, and possibly the new line affect the two
    reporting voltages. Refit all other coordinates at each corner.
    """
    cap,pair = h.gate('broad')
    require(pair is not None, 'Primary pair unavailable')
    p = siblings()
    checked = []
    require(h.model.n==6 and len(h.model.Pt)==192 and h.inputs.laterals==((0,1),(2,3),(4,5)),
            'Unexpected geometry or history')
    require([h.inputs.laterals[i][0] for i in p.actuators]==list(CONTROLS)
            and all(k in h.inputs.laterals[j] for k,j in zip(READERS,p.meters))
            and not set(CONTROLS)&set(READERS), 'Meter / actuator overlap at a terminal')
    np.testing.assert_allclose([K,BASE,ZBASE,4*EFF*K/BASE,2*1.02**2*PS.sigma_v,h.beta],
                               [3,200,.8,DELTA,SIGMA,np.log(192*6)-1.96],atol=1.e-14,rtol=0)
    for i,tree in enumerate(families(h)):
        group = homes(h.inputs,p.groups[i])
        axes = [tuple(range(6)),h.inputs.laterals[2]]+([group] if group else [])
        grid = [(4.,36.),(4.,36.)]+([(4.,16.)] if group else [])
        idx = [tree.family.index(s) for s in axes]
        free = np.setdiff1d(np.arange(len(tree.lo)),idx)
        domain = CheckedDomain(tree.domain(cap))
        for point in product(*grid):
            if saved is None:
                param = tree.fit.copy()
                param[idx] = np.array(point)*EFF
                rhs = tree.c-tree.A[:,idx]@param[idx]
                param[free],_ = boxfit(tree.A[:,free],rhs,tree.lo[free],tree.hi[free])
            else:
                param = np.asarray(saved['corners'][len(checked)]['parameters'])
            np.testing.assert_array_equal(param[idx],np.array(point)*EFF)
            domain.require(fixed(param))
            # Check the original (uncompressed) history residual as well.
            r,x = param.reshape(2,-1)
            z = tree.Z
            prediction = ((h.model.Pt@z.T)*r+(h.model.Qt@z.T)*x)@z
            whitened = prediction-h.model.gamma*prediction.mean(axis=1,keepdims=True)
            score = .5*np.sum((whitened-h.model.Yt)**2)/h.model.sigma2+tree.penalty
            require(abs(score-tree.score(param))<1.e-7 and score<cap-1.e-4,'Historical witness')
            a = np.eye(6)[list(CONTROLS)]*K/BASE
            response = np.stack([(tree.response(u)@param)[list(READERS)] for u in a],axis=1)
            direct = point[0]*p.old[0]+point[1]*p.old[1]
            if group:
                direct += point[2]*p.lines[i]
            np.testing.assert_allclose(response/DELTA,direct/4,rtol=0,atol=1.e-13)
            checked.append(dict(map=i,point=point,parameters=param,score=score,slack=cap-score))
    require(len(checked)==28,'Missing vertex')
    return dict(corners=checked,cap=cap,beta=h.beta,allowance=h.allowance('broad'),
                start=[t.score(t.fit) for t in h.trees],slack=min(x['slack'] for x in checked))


def screening(h):
    """At nonnegative resistance every voltage is monotone in active demand.

    Check both corners of the command envelope, the line boxes, the
    source, every terminal, device headroom and apparent power.
    """
    p,q,v = noon(h.inputs)
    np.testing.assert_allclose([*map(float,p),*map(float,q),float(v)],[*h.p,*h.q,h.v0sq],
                               rtol=1.e-13,atol=1.e-14)
    band = voltage_limits(h)
    low,high = [Fraction(float(z))**2 for z in band]
    require(low<v<high,'Source voltage')
    record = []
    for direction in (-1,1):
        shift = [direction*3 if j in CONTROLS else 0 for j in range(6)]
        after = [a+Fraction(b,200) for a,b in zip(p,shift)]
        eq = equipment(h,np.array(shift)/BASE)
        require(eq['capacity'] and eq['room'] and sum(after)**2+sum(q)**2 < 1,'Command screen')
        for i,group in enumerate(siblings().groups):
            dat = replace(h.inputs,group=homes(h.inputs,group)) if group else h.inputs
            box = bounds(dat,4,after,q,v,bool(group))
            require(all(low<=a<=b<=high for a,b in box),'Voltage envelope')
            record.append(dict(sign=direction,map=i,**eq,extremes=np.sqrt(np.array(box,dtype=float))))
    vmin = min(z['extremes'].min() for z in record)
    vmax = max(z['extremes'].max() for z in record)
    return dict(band=band,min_pu=vmin,max_pu=vmax,source=sqrt(float(v)),corners=record,
                margin_pu=min(vmin-band[0],band[1]-vmax))


def check_histories(stored=None):
    outputs = []
    for j,r in enumerate([0,6]):
        h = build(make_case('small',HISTORY_SEED,r).inputs,4)
        previous = stored[j]['history'] if stored else None
        outputs.append(dict(seed=HISTORY_SEED,calibration_mohm=r,
                            history=historical(h,previous),screen=screening(h)))
    return outputs


def decide(plan, observations, panel):
    """One winner beats every other map. A cycle with no winner is unresolved."""
    alive = np.ones((len(observations),len(panel.groups)),dtype=bool)
    for (i,j),test in zip(panel.pairs,plan['filters'],strict=True):
        require(not test['coin'],'Coincident maps in physical validation')
        positive = (observations*np.asarray(test['normal'])).sum((1,2))>=test['threshold']
        alive[:,i] &= positive
        alive[:,j] &= ~positive
    require(np.all(alive.sum(1)<=1),'Two winners')
    return np.where(alive.any(1),np.argmax(alive,axis=1),-1)


def replay(plans, repeats=REPEATS):
    """One common calibration, forecast, hardware and stream of observation noise.

    The simulator's map and branch values enter only after the profiles
    and score thresholds have been fixed. Four possible AC circuits use
    the same original lines. An inconclusive diagnosis counts as a failure.
    """
    source = make_case('small',HISTORY_SEED,0)
    p = siblings()
    h = build(source.inputs,4)
    cap,_ = h.gate('broad')
    cards = []
    rng = np.random.default_rng(REPLAY_SEED)
    shape = (repeats,2,p.shape[1],3)
    noise = rng.standard_normal(shape)/np.sqrt(p.samples)
    squares = rng.chisquare(p.samples-1,shape)/p.samples

    for i,group in enumerate(p.groups):
        sim = topo.Simulator(replace(source.simulator.f,shared=group,r_shared=.004 if group else 0.))
        inputs = replace(source.inputs,group=homes(source.inputs,group)) if group else source.inputs
        case = replace(source,simulator=sim,inputs=inputs)
        # The audit uses the same historical cutoff for all four trees.
        truth = truth_audit(case,build(inputs,4),cap)
        require(truth['truth_in_set'],'Simulated map outside the history gate')
        meter = sim.meters.base
        gain = np.r_[meter.v0_gain,meter.v_gain[list(READERS)]]
        require(meter.v_noise==PS.sigma_v,'Wrong voltage class')
        errors = (1+gain+meter.v_noise*noise)**2+meter.v_noise**2*squares
        methods = {}
        for mode,plan in plans.items():
            u = np.asarray(plan['u'])
            commands = np.zeros((u.shape[1],6))
            commands[:,CONTROLS] = u.T*K/BASE
            menu = np.concatenate((commands,-commands))
            ac = physical(case,h,menu)
            require(all(r['ok'] for r in ac.checks),'AC check failed')
            cols = [0]+[j+1 for j in READERS]
            volts = ac.voltages[:,cols].reshape(2,u.shape[1],3)
            # Exact average of squared noisy magnitudes, with fixed gains
            # and independent relative Gaussian reading errors in each window.
            readings = errors*volts**2
            drops = readings[...,:1]-readings[...,1:]
            y = ((drops[:,0]-drops[:,1])/(2*DELTA)).transpose((0,2,1))
            picks = decide(plan,y,p)
            values,counts = np.unique(picks,return_counts=True)
            right = int(np.sum(picks==i))
            unresolved = int(np.sum(picks<0))
            methods[mode] = dict(total=repeats,correct=right,undecided=unresolved,
                                 wrong=repeats-right-unresolved,
                                 picks={str(k):int(n) for k,n in zip(values,counts,strict=True)},
                                 mean=y.mean(0),sd=y.std(0,ddof=1),checks=ac.checks,
                                 commands_kw=menu*BASE,voltages=ac.voltages)
        cards.append(dict(map=i,group=group,truth=truth,methods=methods,hardware_gains=gain))
    return dict(seed=REPLAY_SEED,trials_per_map=repeats,calibration='small-21-0',
                sample_count=p.samples,cards=cards)
