"""Independently check the finite-sample statements.

Use scalar action codes and an integer Gram matrix in the original meter
coordinates. Certify the displayed strict inequalities with outward
rounding, a Taylor integral and rational arguments to the normal CDF.
"""
from argparse import ArgumentParser
from collections import Counter
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import comb, erfc, fsum, isqrt, sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np

from .algebra import proper, require
from .frontier import plan
from .records import inputs, read, save
from .reliability import SOURCES
from .schedules import schedule61, schedule96

Q = 10**10     # grid for the arguments of Phi
S = 10**40     # grid for probabilities
UNIT = F(3, 20000)**2 / (8*F(2601, 2500000)**2)


def floor_sqrt(x, scale):
    return isqrt(x.numerator * scale**2 // x.denominator)


def density_bounds():
    # Machin's identity and adjacent alternating sums for arctan(1/k).
    def atan(k):
        hi = sum(F((-1)**i, k**(2*i+1)*(2*i+1)) for i in range(39))
        return hi-F(1, 79*k**79), hi
    a, b = atan(5)
    c, d = atan(239)
    return floor_sqrt(1/(32*b-8*c), S), 1+floor_sqrt(1/(32*a-8*d), S)


LOW, HIGH = density_bounds()


@lru_cache(maxsize=16384)
def cdf(z):
    """Lower and upper integer multiples of 1/S for Phi(z/Q)."""
    if z < -8*Q:
        return 0, cdf(-8*Q)[1]
    if z < 0:
        lo, hi = cdf(-z)
        return S-hi, S-lo
    if z > 8*Q:
        return cdf(8*Q)[0], S
    # Integrate the even (upper) and odd (lower) Taylor bounds for exp(-t^2/2).
    lo = hi = a = b = z*(S//Q)
    for i in range(1, 162):
        num = z*z*(2*i-1)
        den = Q*Q*2*i*(2*i+1)
        a = a*num//den
        b = (b*num+den-1)//den
        if i % 2:
            lo -= b
            if i < 161:
                hi -= a
        else:
            lo += a
            hi += b
    lower = S//2+lo*LOW//S
    upper = S//2+(hi*HIGH+S-1)//S
    require(0 <= lower <= upper <= S and upper-lower < 10**20, "CDF enclosure failed")
    return lower, upper


def prove(target, k, terms):
    """A lower bound above 1 excludes the requested accuracy for any classifier."""
    p = F(target)
    # This first guess has no authority. Check the quantile inequality exactly.
    u = int(NormalDist().inv_cdf(float(p))*Q)-2
    require(cdf(u)[1]*p.denominator <= p.numerator*S, "Lower bound on quantile")
    total = sum(n*cdf(u-1-floor_sqrt(2*UNIT*k*v, Q))[0] for n, v in terms)
    require(total > S, f"No contradiction at target {target}, K={k}")
    return dict(target=target, K=k, total_lower=str(F(total, S)), minimum=float(total/S))


def size_terms(integer):
    terms = [(1, F(0))]
    for r in range(2, 12):
        if integer and r == 2:
            terms += [(36, F(191, 144)), (30, F(95, 36))]
            continue
        # One double pulse. Exactly one hit, or both hits, gives 4/3 before centering.
        count = comb(12, r)
        one = 2*comb(9, r-2)
        two = comb(9, r-3) if r >= 3 else 0
        m = F(one+2*two, 2*count)
        v = F(4, 3)*(F(one+two, count)-m*m)
        terms.append((count, 48*v))
    return terms


def raw(orders):
    groups = proper(12)
    a = [x for x in orders if x.read]
    codes = np.array([[j for op in a for j in op.code(s)] for s in groups], dtype=np.int32)
    dual = codes.copy()
    e = []
    pos = 0
    for op in a:
        m = len(op.read)
        col = codes[:, pos:pos+m]
        dual[:, pos:pos+m] = 6*col-(6//(m+1))*col.sum(1, keepdims=True)
        e.extend([op.single]*m)
        pos += m
    diff = dual @ np.array(e, np.int32)
    c = sum(3 if len(op.read) == 1 else 4 for op in a if op.single)
    require(c > 0 and diff.min() >= 0 and diff.max() <= c, "Common reference")
    flat = (codes*dual).sum(1)*c-diff.astype(np.int64)**2
    return codes, dual, diff, c, flat


def check_union(data, k, expected):
    """Independently upper-bound the actual sum of Gaussian tails on every row."""
    x, y, b, c, diag = data
    # D = (diag[i]+diag[j]-2*(c*x_i'W*x_j - b_i*b_j)) G / (3c).
    n = len(diag)
    upper = {}
    best, checked = 0, 0
    unit = UNIT*k/(3*c)
    require(x.shape[1] <= 96 and c <= 192 and abs(y).max() <= 6, "Integer ranges")
    for i in range(0, n, 128):
        ii = np.arange(i, min(i+128, n))
        # All products and partial sums fit in signed 32 bits.
        cross = c*(x[ii] @ y.T)-b[ii, None]*b
        values = diag[ii, None]+diag-2*cross
        require((values[np.arange(len(ii)), ii] == 0).all(), "Diagonal")
        for row in values:
            count = np.bincount(row)
            require(count[0] == 1, "Unseparated pair")
            ix = np.flatnonzero(count)[1:]
            for j in ix:
                t = int(j)
                if t not in upper:
                    d = t*unit
                    require(d > F(23, 5), "Inside the margin")
                    r = (d-F(23, 5))**2/(2*d)
                    upper[t] = cdf(-floor_sqrt(r, Q))[1]
            value = sum(int(count[j])*upper[int(j)] for j in ix)
            best = max(best, value)
            checked += len(row)-1
    require(checked == n*(n-1) and 20*best < S and
            expected-1.e-13 <= best/S <= expected+1.e-9, "Sufficient probability bound")
    return dict(K=k, maximum_upper=str(F(best, S)), pairs=checked//2, value=best/S)


def verify(tables, out):
    info = read(tables/"reliability.json")
    require(inputs(SOURCES) == info["software"], "Unrecognized run")
    with (tables/"sampling.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    require([int(x["slots"]) for x in rows] == list(range(61, 97)), "Schedule list")
    univ = [prove(".0452", 60, size_terms(False)), prove(".0439", 60, size_terms(True)),
            prove(".95", 2319, size_terms(False)), prove(".95", 3118, size_terms(True))]
    require(info["universal_terms"] == [[m, str(v)] for m, v in size_terms(True)], "Averaging")
    with (tables/"sampling_primary.csv").open(encoding="utf8") as f:
        endpoints = list(csv.DictReader(f))
    require(len(endpoints) == 8, "Primary rows missing")
    checked = {}
    result = {}
    for row in rows+endpoints:
        slots = int(row["slots"])
        case = row.get("case")
        if case:
            active = range(1, 12) if case.startswith("n6-66-") else range(12)
            op = schedule61 if slots == 61 else schedule96
            name = "primary-"+case+"-"+str(slots)
            orders = op(active)
        else:
            name = "sweep-"+str(slots)
            orders = plan(slots)
        key = tuple(orders)
        if key in checked:
            previous, proof = checked[key]
            require(all(previous[k] == row[k] for k in row if k != "case"), "Same schedule differs")
            result[name] = proof
            continue
        data = raw(orders)
        c, flat = data[-2:]
        terms = [(n, F(int(v), 3*c)) for v, n in Counter(flat).items()]
        for k in (1, 60, 600, 2146):
            z = NormalDist().inv_cdf(float(row[f"upper_{k}"]))
            mass = fsum(count*.5*erfc(sqrt(float(UNIT*k*v))-z/sqrt(2)) for count, v in terms)
            require(abs(mass-1) < 1.e-10, "Occupancy mismatch")
        if slots in (61, 62, 96):
            target = {61: ".027", 62: ".0268", 96: ".0422" if case else ".041"}[slots]
            lo = prove(".95", int(row["necessary_K95"])-1, terms)
            hi = check_union(data, int(row["sufficient_K95"]), float(row["current_union"]))
            proof = dict(ceiling=prove(target, 60, terms), necessary=lo, sufficient=hi)
            result[name] = proof
            if case:
                checked[key] = (row, proof)
            print(name, lo["minimum"], hi["value"], flush=True)
    save(out, dict(software=inputs(SOURCES+["reliability_check.py"]), all_schedules=univ,
                   computed_roots=(len(rows)+len(endpoints))*4, specific=result,
                   cases=list(info["histories"]), precision=[Q, S]))


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("tables", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    verify(args.tables, args.out)
