"""Independent small-panel check using Gram matrices for the filters.

This comparator keeps an entire matrix per pair. It uses box vertices,
a Schur-complement constraint and Clarabel rather than a closest-pair
oracle, LP distance cuts or an eigenvector exchange. Only the scalar
Gaussian tails are approximated by iterative tangents.
"""
from itertools import product
from math import pi, sqrt
from time import perf_counter
import warnings

import cvxpy as cp
import numpy as np
from scipy.special import ndtr

from .model import require


def compare(panel, mode, tolerance=1.e-7):
    start = perf_counter()
    n,r = len(panel.groups),len(panel.meters)
    m = len(panel.actuators)
    overlap = sorted(set(panel.actuators)&set(panel.meters))
    require(n<=5 and len(overlap)<=3, 'Comparator enumerates response corners')
    covariance = np.eye(r)+np.ones((r,r))
    noise = 2*(1.02**2)*.0005
    gain = 3/200*2*.004/.8*sqrt(2*panel.samples)/noise
    variables = cp.Variable((m,m),symmetric=True)
    bound = cp.Variable()
    z = cp.Variable((n,n))
    p = cp.Variable((n,n))
    constraints = [variables >> 0,cp.trace(variables)<=1,
                   z>=0,cp.diag(z)==0,p>=0,cp.diag(p)==0,cp.sum(p,axis=1)<=bound]
    if mode in ['base','thresholds']:
        constraints.append(variables==cp.diag(cp.diag(variables)))
    if mode in ['base','profiles']:
        constraints.append(z==z.T)

    blocks = []
    for i,j in panel.pairs:
        # Normal B, with Z=B U^T and Y=B B^T. The unused part of B
        # can be dropped when recovering from an arbitrary PSD block.
        cross = cp.Variable((r,m))
        y = cp.Variable((r,r),symmetric=True)
        gram = cp.bmat([[variables,cross.T],[cross,y]])
        constraints.extend([gram >> 0,cp.trace(covariance@y)<=1])
        vertices = []
        for q in product(*([(-15,15)]*(1+len(overlap))+
                      [(panel.floor,panel.ceiling)]*2)):
            old = dict(zip(overlap,q[1:-2],strict=True))
            gi,gj = panel.groups[i], panel.groups[j]
            data = [[q[0]+(old[a] if a==b else 0)+q[-2]*(a in gi and b in gi)
                         - q[-1]*(a in gj and b in gj)
                     for b in panel.actuators] for a in panel.meters]
            vertices.append(np.asarray(data).ravel())
        vertices = np.unique(vertices,axis=0)
        constraints.append(gain*vertices@cp.vec(cross,order='C')>=z[i,j]+z[j,i])
        blocks.append(gram)

    def tangent(point):
        density = np.exp(-.5*point**2)/sqrt(2*pi)
        value = ndtr(-point)+density*point
        np.fill_diagonal(value,0.)
        constraints.append(p >= value-cp.multiply(density,z))

    for level in np.arange(0.,6.01,.25):
        tangent(np.full((n,n),level))
    values,diagnostics = [],set()
    for _ in range(25):
        problem = cp.Problem(cp.Minimize(bound),constraints)
        with warnings.catch_warnings(record=True) as detail:
            val = problem.solve(solver='CLARABEL',tol_gap_abs=2.e-9,tol_feas=2.e-9,
                                tol_gap_rel=2.e-9,max_iter=250)
            diagnostics.update(str(i.message) for i in detail)
        require(problem.status in ('optimal','optimal_inaccurate'),problem.status)
        x = np.maximum(z.value,0)
        risk = ndtr(-x)
        np.fill_diagonal(risk,0.)
        merit = max(risk.sum(1))
        residual = max(float(np.max(c.violation())) for c in constraints)
        values.append(dict(solver_value=val,risk_at_margins=merit,violation=residual,
                           status=problem.status,iterations=problem.solver_stats.num_iters))
        if abs(merit-val) < tolerance and residual < 2.e-7:
            break
        tangent(x)
    require(abs(merit-val) < tolerance and residual < 2.e-7,'Reference not settled')
    return dict(seconds=perf_counter()-start, method='filter_sdp', trace=values,
                solver_value=val, estimate=merit, X=variables.value,
                warnings=sorted(diagnostics),blocks=len(blocks))
