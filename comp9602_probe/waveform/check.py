"""Replay a short optimality certificate, independently of the LP solver.

Each nonnegative price can be applied to any valid row of its type.
The verifier rebuilds the rows with exact rationals, encloses the
Gaussian functions, and minimizes the remaining linear expression over
the bounded variable box. No solver feasibility status is used here.
"""
from fractions import Fraction as F
from functools import lru_cache

from multi.reliability_check import LOW, HIGH, Q, S, cdf, floor_sqrt
from .model import require
from .solve import Layout, MODES


def exact(x):
    return F(float(x))


def gain(p):
    return 2*p.samples*(F(3,20000)/F(2601,2500000))**2


@lru_cache(maxsize=4096)
def gaussian(v):
    """Lower normal tail and bounds on the standard normal density at v/Q."""
    require(0 <= v <= 8*Q, 'Density range')
    a = b = left = right = S
    for n in range(1,193):
        u,den = v*v,2*n*Q*Q
        a,b = a*u//den, (b*u+den-1)//den
        if n % 2:
            left -= b
            right -= a
        else:
            if n < 192:
                left += a
            right += b
    require(0 <= left <= right and right-left < 10**18,'Density enclosure')
    return F(cdf(-v)[0],S),F(left*LOW,S*S),F(right*HIGH,S*S)


def patterns(p):
    """Construct the coefficient matrices using physical lateral labels."""
    def pattern(s):
        return [[int(i in s and j in s) for j in p.actuators] for i in p.meters]
    old = [pattern(range(p.d))]+[pattern({i}) for i in sorted(set(p.actuators)&set(p.meters))]
    return old,[pattern(g) for g in p.groups]


def difference(p, pair, values, radius):
    """Use a feasible impedance witness on both sides of each comparison."""
    old,lines = patterns(p)
    i,j = pair
    w = list(map(exact,values))
    n = len(old)
    require(all(abs(x)<=exact(radius) for x in w[:n]), 'Old line outside certified range')
    require(all(exact(p.floor)<=x<=exact(p.ceiling) for x in w[n:]), 'Added line range')
    P = old+([lines[i]] if p.groups[i] else [])+([lines[j]] if p.groups[j] else [])
    require(len(P)==len(w), 'Wrong number of coefficients')
    if p.groups[j]:
        w[-1] *= -1
    r,m = p.shape
    return [[sum(q*B[a][b] for q,B in zip(w,P,strict=True)) for b in range(m)] for a in range(r)]


def dual(p,mode,prices,radius):
    """Bound from below even if the supplied dual prices are not stationary."""
    a = Layout(p,mode)
    g = [F(0)]*a.nt+[F(1)]
    intercept = F(0)
    r,m = p.shape
    limit2 = gain(p)*r*m*max(F(1),exact(p.floor))**2
    require(a.limit**2 >= limit2, 'Unjustified margin cap')
    require(0 <= radius <= 15, 'Wrong old-line difference limit')
    largest = 0.
    for code,y in prices:
        lam = exact(y)
        require(lam>=0, 'Negative price')
        kind,*args = code
        if kind=='risk':
            i, = args
            g[-1] -= lam
            for k,u in enumerate(a.owners):
                if i==u:
                    g[a.nq+k] += lam
        elif kind=='tail':
            k,x = args
            t = min(8*Q,max(0,int(float(x)*Q)))
            q,lo,hi = gaussian(t)
            intercept += lam*(q+lo*F(t,Q))
            g[a.margin(k)] -= lam*hi
            g[a.nq+k] -= lam
        elif kind=='coincident':
            k,params = args
            d = difference(p,a.pairs[k],params,radius)
            require(not any(any(v) for v in d),'Coincidence witness')
            for j in (2*k,2*k+1):
                g[a.margin(j)] += lam
        elif kind=='pair':
            k,x,params = args
            t = exact(x)
            d = difference(p,a.pairs[k],params,radius)
            largest = max(largest,max(abs(x) for x in params[:len(p.old)]))
            intercept -= lam*t*t
            for j in (2*k,2*k+1):
                g[a.margin(j)] += 2*lam*t
            for j,(v,w) in enumerate(a.ij):
                coefficient = sum(row[v]*row[w] for row in d)
                coefficient -= sum(row[v] for row in d)*sum(row[w] for row in d)/(r+1)
                g[j] -= lam*gain(p)*coefficient*(1 if v==w else 2)
        elif kind=='psd':
            v = list(map(exact,args[0]))
            for j,(b,c) in enumerate(a.ij):
                g[j] -= lam*v[b]*v[c]*(1 if b==c else 2)
        else:
            raise ValueError(kind)
    # trace(X)=1 and the diagonal lies in the simplex. Off-diagonal
    # entries of a PSD matrix of trace one have absolute value <= 1/2.
    low = intercept+min(g[j] for j,(v,w) in enumerate(a.ij) if v==w)
    low -= sum(abs(g[j]) for j,(v,w) in enumerate(a.ij) if v!=w)/2
    low += sum(min(0,x)*a.limit for x in g[a.nx:a.nq])
    low += sum(min(0,x) for x in g[a.nq:a.nt])/F(2)
    low += min(0,g[-1])*F(a.k-1,2)
    return max(F(0),low),largest


def transpose(a):
    return list(zip(*a,strict=True))


def feasible(p,mode,plan,radius=15):
    """Exact energy, support gaps, and upward rounded sums of normal tails."""
    corr,shift = MODES[mode]
    u = [list(map(exact,row)) for row in plan['u']]
    old,lines = patterns(p)
    n,m = p.shape
    require(len(u)==m and all(len(row)==m for row in u), 'Wrong profile dimensions')
    energy = sum(x*x for row in u for x in row)
    require(energy<=1, 'Power budget')
    if not corr:
        for i in range(m):
            for j in range(i):
                require(sum(a*b for a,b in zip(u[i],u[j]))==0,'Profiles are not orthogonal')
    sums = [F(0)]*len(p.groups)
    for (i,j),w in zip(p.pairs,plan['filters'],strict=True):
        require((i,j)==tuple(w['pair']), 'Filter order')
        if w['coin']:
            sums[i] += F(1,2)
            sums[j] += F(1,2)
            continue
        normal = [list(map(exact,row)) for row in w['normal']]
        require(len(normal)==n and all(len(row)==m for row in normal), 'Wrong score dimensions')
        h = [[sum(a*b for a,b in zip(row,profile)) for profile in u] for row in normal]

        def coeff(P):
            return sum(h[v][l]*P[v][l] for v in range(n) for l in range(m))

        ri,rj = coeff(lines[i]),coeff(lines[j])
        lo = sum(exact(radius)*min(0,coeff(z)) for z in old)
        hi = sum(exact(radius)*max(0,coeff(z)) for z in old)
        lo += min(ri*exact(p.floor),ri*exact(p.ceiling))
        hi += max(rj*exact(p.floor),rj*exact(p.ceiling))
        sd2 = sum(sum(col)**2+sum(x*x for x in col) for col in transpose(normal))/gain(p)
        frac = exact(w['split'])
        require(0 <= frac <= 1 and (shift or frac==F(1,2)), 'Illegal margin split')
        b = lo-frac*(lo-hi)
        rounded = exact(w['threshold'])
        require(hi<=rounded<=lo and sd2>0 and abs(rounded-b)<F(1,10**10),'Invalid threshold')
        # Cover the exact midpoint or split and its stored implementation.
        for owner,dist in [(i,lo-max(rounded,b)),(j,min(rounded,b)-hi)]:
            z = floor_sqrt(dist**2/sd2,Q)
            sums[owner] += F(cdf(-z)[1],S)
    return max(sums),energy


def checked(p,out,inner=None):
    """An inner witness set suffices on the lower side only."""
    radius = out['radius']
    require(inner is None or 0<=inner<=radius,'Box order')
    low,largest = dual(p,out['mode'],out['certificate'],radius if inner is None else inner)
    high,energy = feasible(p,out['mode'],out['plan'],radius)
    require(low<=high and abs(float(high)-out['upper'])<=2.e-9, 'Independent check failed')
    require(abs(float(low)-out['lower'])<1.e-8,'LP certificate mismatch')
    # Use 12-place outward rounding for convenient, short archive fields.
    unit = 10**12
    a,b = int(low*unit),-((-high*unit)//1)
    return dict(lower=a/unit,upper=int(b)/unit,gap=(int(b)-a)/unit,energy=float(energy),
                largest_old_difference=float(largest),active_rows=len(out['certificate']),
                lower_ticks=a,upper_ticks=int(b),ticks=unit)
