"""A single LP exchange loop for a convex, semi-infinite design problem.

Use a trace-one Gram matrix (energy cannot hurt), directed standardized
margins, individual normal tails and one risk epigraph. Omit the
off-diagonal entries or identify opposite margins for the two controls.
"""
from math import ceil, exp, pi, sqrt
from time import perf_counter

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.special import ndtr

from .model import Channel, OUTER, factor, require

MODES = {'base': (False,False), 'profiles': (True,False),
         'thresholds': (False,True), 'joint': (True,True)}


class Layout:
    def __init__(self, panel, mode):
        corr, shift = MODES[mode]
        self.p, self.mode = panel, mode
        r,m = panel.shape
        self.m, self.k = m, len(panel.groups)
        self.pairs = panel.pairs
        self.ij = tuple((i,j) for i in range(m) for j in range(i,m) if corr or i==j)
        self.nx = len(self.ij)
        self.ns = 1 if not shift else 2
        self.nq = self.nx+self.ns*len(self.pairs)
        self.nt = self.nq+2*len(self.pairs)
        self.n = self.nt+1
        self.c = np.zeros(self.n)
        self.c[-1] = 1.
        # Equal old lines and both new lines at the floor furnish a
        # common upper bound on every attainable standardized distance.
        self.limit = ceil(sqrt(panel.kappa*r*m)*max(1.,panel.floor))+1
        self.bounds = [(0.,1.) if i==j else (-.5,.5) for i,j in self.ij]
        self.bounds += [(0.,self.limit)]*(self.nq-self.nx)+[(0.,.5)]*(self.nt-self.nq)
        self.bounds += [(0.,(self.k-1)/2)]
        self.trace = np.array([float(a==b) for a,b in self.ij]+[0.]*(self.n-self.nx))
        self.owners = np.array(self.pairs).ravel()

    def margin(self, k):
        return self.nx+(k if self.ns == 2 else k//2)

    def matrix(self,y):
        x = np.zeros((self.m,self.m))
        for j,(a,b) in enumerate(self.ij):
            x[a,b] = x[b,a] = y[j]
        return x

    def split(self,y):
        s = np.maximum(0.,y[self.nx:self.nq]).reshape((-1,self.ns))
        return np.array([.5 if self.ns==1 or sum(row)==0 else row[0]/sum(row) for row in s])


def row(model, layout, code):
    """Represent each supporting inequality by a sparse a and b with a'y <= b."""
    kind,*args = code
    if kind=='risk':
        i, = args
        return {layout.nt:-1., **{layout.nq+k:1. for k in np.where(layout.owners==i)[0]}}, 0.
    if kind=='tail':
        k,v = args
        phi = exp(-v*v/2)/sqrt(2*pi)
        return {layout.margin(k):-phi,layout.nq+k:-1.}, -ndtr(-v)-phi*v
    lhs = {}
    if kind=='coincident':
        l,_ = args
        for k in (2*l,2*l+1):
            i = layout.margin(k)
            lhs[i] = lhs.get(i,0.)+1.
        return lhs,0.
    if kind=='pair':
        l,s,z = args
        g = model.matrix_cost(layout.pairs[l],z)
        for k in (2*l,2*l+1):
            i = layout.margin(k)
            lhs[i] = lhs.get(i,0.)+2*s
        rhs = s*s
    elif kind=='psd':
        v, = args
        g = np.outer(v,v)
        rhs = 0.
    else:
        raise ValueError(kind)
    for k,(a,b) in enumerate(layout.ij):
        lhs[k] = -g[a,b] if a==b else -g[a,b]-g[b,a]
    return lhs, rhs


class Master:
    def __init__(self, model, mode):
        self.model = model
        self.layout = layout = Layout(model.p, mode)
        self.rows, self.codes, self.seen = [], [], set()
        for i in range(layout.k):
            self.add(('risk',i))

    def add(self, code, y=None):
        if code in self.seen:
            return
        lhs,rhs = row(self.model,self.layout,code)
        if y is not None and sum(v*y[i] for i,v in lhs.items()) <= rhs+2.e-10:
            return
        self.codes.append(code)
        self.rows.append((lhs,rhs))
        self.seen.add(code)

    def next(self):
        a = self.layout
        vals,ii,jj = [],[],[]
        for i,(coeff,_) in enumerate(self.rows):
            for j,x in coeff.items():
                if x:
                    ii.append(i)
                    jj.append(j)
                    vals.append(x)
        L = coo_matrix((vals,(ii,jj)), shape=(len(self.rows),a.n)).tocsr()
        b = np.asarray([v for _,v in self.rows])
        res = linprog(a.c, L, b, a.trace[None,:], [1.], a.bounds,
                      method='highs-ds', options=dict(primal_feasibility_tolerance=1.e-9,
                                                     dual_feasibility_tolerance=1.e-9))
        if not res.success:
            raise ArithmeticError(res.message)
        # A sign-corrected dual bound. Minimize the Lagrangian residual
        # over the entire variable box, with the trace fixed at one.
        mu = np.maximum(0.,-res.ineqlin.marginals)
        g = a.c+L.T@mu
        diag = a.trace==1.
        low = min(g[diag])-b@mu
        g[diag] = 0.
        bounds = np.array(a.bounds)
        low += np.minimum(g*bounds[:,0],g*bounds[:,1]).sum()
        active = [(self.codes[i],mu[i]) for i in np.flatnonzero(mu)]
        return res.x,low,active,res.nit

    def cuts(self, work, y=None):
        """At y=None seed with tangents at an equal-energy feasible point."""
        a = self.layout
        if y is not None:
            eig,v = np.linalg.eigh(a.matrix(y))
            for j in np.flatnonzero(eig < -1.e-10):
                self.add(('psd',tuple(v[:,j])),y)
        for l, plane in enumerate(work['filters']):
            s = 0.
            for k in (2*l,2*l+1):
                u = plane['separation']/2 if y is None else max(0.,y[a.margin(k)])
                s += u
                self.add(('tail',k,float(u)),y)
            z = tuple(plane['parameters'])
            if not any(z):
                self.add(('coincident',l,z),y)
            else:
                self.add(('pair',l,float(s),z),y)


def solve(panel, mode='joint', *, tol=1.e-8, radius=OUTER, iterations=250):
    """Solve the box model. Do not silently accept a missed gap tolerance."""
    require(0 < radius <= OUTER and tol > 0 and iterations >= 1, "Algorithm parameters")
    start = perf_counter()
    channel = Channel(panel)
    master = Master(channel,mode)
    a = master.layout
    best = channel.assess(factor(np.eye(a.m)),radius=radius)
    high, low = float(best['upper']), -np.inf
    history,cert = [],None
    master.cuts(best)
    for k in range(1,iterations+1):
        y,dual,prices,nit = master.next()
        if dual > low:
            low,cert = dual,prices
        x = a.matrix(y)
        work = channel.assess(factor(x),a.split(y),radius)
        if work['upper'] < high:
            high,best = float(work['upper']),work
        history.append(dict(round=k,lp=float(y[-1]),dual=float(dual),
                            lower=float(low),upper=high,rows=len(master.rows),simplex=nit,
                            smallest_eigenvalue=float(np.linalg.eigvalsh(x)[0])))
        require(low <= high+5.e-9, "Crossed numerical bounds")
        if high-low <= tol:
            break
        before = len(master.rows)
        master.cuts(work,y)
        if len(master.rows)==before:
            break
    return dict(mode=mode,radius=radius,tol=tol,seconds=perf_counter()-start,
                lower=float(low),upper=high,certificate=cert,plan=best,trace=history,
                status=('gap' if high-low<=tol else 'limit' if k==iterations else 'stalled'))
