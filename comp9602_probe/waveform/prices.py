"""Checks for interpreting the optimum, separate from the LP algorithm.

For the sequential comparison, hold the midpoint-designed commands
exactly fixed. The KKT equations give a candidate threshold split. A
primal/dual calculation checks its accuracy without trusting the root
finder. No parameters or decisions from the AC test enter these checks.
"""
from fractions import Fraction
from math import log

import numpy as np
from scipy.optimize import root
from scipy.special import ndtr,softmax

from .check import difference, dual, exact, feasible, gain
from .model import Channel, require, siblings
from .normal import Q, floor_sqrt, gaussian


def fixed_lower(panel,plan,prices,inner):
    """Weighted risk at ANY split of the same profile, rounded down.

    One historical mean difference supplies an upper bound on the sum of
    attainable margins. The two normal tangents bound the weighted tails
    from below, even with imperfect prices and tangent locations.
    """
    lam = list(map(exact,prices))
    require(len(lam)==len(panel.groups) and min(lam)>0,'Price domain')
    u = [list(map(exact,row)) for row in plan['u']]
    total = Fraction(0)
    for pair,f in zip(panel.pairs,plan['filters'],strict=True):
        D = difference(panel,pair,f['parameters'],inner)
        columns = [[sum(a*b for a,b in zip(row,x,strict=True)) for row in D]
                   for x in zip(*u,strict=True)]
        d2 = gain(panel)*sum(sum(z*z for z in col)-sum(col)**2/(len(col)+1)
                             for col in columns)
        upper = Fraction(floor_sqrt(d2,Q)+1,Q)
        slopes = []
        for i,s in zip(pair,f['margins'],strict=True):
            v = int(s*Q)
            tail,lo,hi = gaussian(v)
            total += lam[i]*(tail+lo*Fraction(v,Q))
            slopes.append(lam[i]*hi)
        total -= max(slopes)*upper
    return total/sum(lam)


def frozen_commands(panel,plan,inner):
    """Only reallocate thresholds on the reported midpoint-optimal plan."""
    pairs = panel.pairs
    n = len(panel.groups)
    dist = np.array([f['separation'] for f in plan['filters']])
    require(min(dist)>0,'Separated maps needed')

    def shares(log_weights):
        return [np.clip(.5+(log_weights[i]-log_weights[j])/(d*d),0.,1.)
                for (i,j),d in zip(pairs,dist,strict=True)]

    def residual(x):
        loss = np.zeros(n)
        for (i,j),d,t in zip(pairs,dist,shares(np.r_[x,0.]),strict=True):
            loss[i] += ndtr(-d*t)
            loss[j] += ndtr(-d*(1-t))
        return loss[:-1]-loss[-1]

    r = root(residual,np.zeros(n-1),tol=1.e-11)
    require(r.success and max(abs(residual(r.x)))<1.e-9,'Threshold equations')
    weights = softmax(np.r_[r.x,0.])
    alt = Channel(panel).assess(np.array(plan['u']),shares(np.r_[r.x,0.]))
    low = fixed_lower(panel,alt,weights,inner)
    upper,_ = feasible(panel,'joint',alt)
    require(low<=upper and upper-low<Fraction(1,10**8),'Frozen commands gap')
    scale = 10**12
    return dict(lower=(low*scale//1)/scale,upper=-(-upper*scale//1)/scale,
                weights=weights,risks=alt['sums'],splits=[f['split'] for f in alt['filters']])


def equilibrium(solution):
    """Rebuild the two sets of shadow prices from active LP rows."""
    p = siblings()
    c = Channel(p)
    lam = np.zeros(len(p.groups))
    value = np.zeros((2,2))
    for row,price in solution['certificate']:
        if row[0]=='risk':
            lam[row[1]] += price
        if row[0]=='pair':
            _,l,_,params = row
            value += price*c.matrix_cost(p.pairs[l],params)
    plan = solution['plan']
    x = np.asarray(plan['X'])
    require(min(lam)>0 and abs(sum(lam)-1)<1.e-7,'Risk prices')
    require(np.ptp(plan['sums'])<2.e-8,'Unbalanced map risks')
    require(np.linalg.eigvalsh(x)[0]>.2,'Expected full-rank optimum')
    require(np.ptp(np.linalg.eigvalsh(value))<1.e-7,'Unbalanced energy prices')
    residuals = []
    for (i,j),f in zip(p.pairs,plan['filters'],strict=True):
        a,b = f['margins']
        residuals.append(abs((a-b)/2-log(lam[i]/lam[j])/(a+b)))
    require(max(residuals)<.002,'KKT price check')
    return dict(weights=lam,matrix=value,largest_split_residual=max(residuals))


def angle_bound(restricted,inner):
    """Reuse the diagonal-X prices after freeing its off-diagonal entry.

    Every finite row used by the diagonal master is the restriction
    of a valid full row. Keeping X_AC=z fixed, add back its exact
    coefficient without minimizing over it. Other domains in the
    Lagrangian bound are unchanged. Any trace slack can first be put
    on the diagonal, leaving z unchanged.
    """
    p = siblings()
    require(restricted['mode']=='thresholds','Need freely optimized splittings at z=0')
    cert = restricted['certificate']
    intercept,_ = dual(p,'thresholds',cert,inner)
    require(intercept>0,'Need a positive untruncated lower bound')
    slope = Fraction(0)
    for row,price in cert:
        if row[0]=='pair':
            _,l,_,params = row
            d = difference(p,p.pairs[l],params,inner)
            a,b = zip(*d,strict=True)
            entry = sum(x*y for x,y in d)-sum(a)*sum(b)/3
            slope -= 2*exact(price)*gain(p)*entry
        elif row[0]=='psd':
            v,w = row[1]
            slope -= 2*exact(price)*exact(v)*exact(w)
    target = Fraction(1,20)
    require(slope>0 and intercept>target,'No directional conclusion')
    cutoff = (target-intercept)/slope
    require(cutoff < Fraction(-18,1000),'Check the illustrative five-percent criterion')
    def enclose(x):
        scale = 10**12
        return [int(x*scale//1)/scale,int(-(-x*scale//1))/scale]
    return dict(intercept=enclose(intercept),slope=enclose(slope),max_cross=enclose(cutoff))


def diagnostics(data):
    p = siblings()
    rows = {row['solution']['mode']:row['solution'] for row in data
            if row['samples']==p.samples and row['laterals']==3}
    from .feeder import INNER
    result = frozen_commands(p,rows['profiles']['plan'],INNER)
    require(rows['joint']['upper']<result['lower']<result['upper']<.05,
            'Sequential comparison')
    return dict(equilibrium=equilibrium(rows['joint']),sequential=result,
                angle=angle_bound(rows['thresholds'],INNER))


def main():
    import json
    from argparse import ArgumentParser
    from pathlib import Path
    from threadpoolctl import threadpool_limits
    from .study import encoded, read, save
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    cli.add_argument('--check',action='store_true')
    a = cli.parse_args()
    path = a.folder/'prices.json'
    with threadpool_limits(limits=1):
        out = diagnostics(read(a.folder/'designs.json.gz'))
    if a.check:
        require(json.loads(encoded(out))==read(path),'Changed price check')
    else:
        save(path,out)
    pair = out['sequential']
    print('Fix midpoint-designed profiles, then retune only the margins.',
          'Bound in', (pair['lower'],pair['upper']))
    print('Weighted matrix from the joint LP cuts:\n',out['equilibrium']['matrix'])
    print('Upper limit on X_AC for a 5 percent bound:',out['angle']['max_cross'])


if __name__=='__main__':
    main()
