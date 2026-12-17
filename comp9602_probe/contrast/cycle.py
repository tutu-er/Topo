"""General construction when the time limit permits one pulse per lateral pair.

No search over maps is needed for the path decoder. Each purchased row
is a difference of adjacent clique indicators, up to a known sign.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as F
import json
from math import ceil, comb
from pathlib import Path

import numpy as np
from scipy.special import ndtri

from multi.algebra import require
from .design import IDLE, counts, integer_bound
from .risk import DELTA, GAMMA, tail


@dataclass(frozen=True)
class Cycle:
    d: int
    edges: tuple
    rows: tuple
    signs: tuple


def cycle(d, passive=None):
    """Return a cycle on the M lateral pairs. Reserve one label for reading."""
    if not isinstance(d, int) or d < 4:
        raise ValueError("Use d >= 4")
    special = d-1 if passive is None else passive
    if special not in range(d):
        raise ValueError("Invalid passive lateral")
    active = [i for i in range(d) if i != special]
    e = []
    for r, i in enumerate(active):
        prev, nxt = active[r-1], active[(r+1) % len(active)]
        # A block begins with its incoming ring edge. Add the link to the
        # passive label, then assign each remaining chord to its smaller end.
        other = [prev, special]+[j for j in active if i < j and j not in (prev, nxt)]
        e.extend((min(i, j), max(i, j)) for j in other)
    require(len(set(e)) == len(e) == comb(d, 2), "Edge partition")
    rows, signs = [], []
    for a, b in zip(e, e[1:]+e[:1], strict=True):
        i, = set(a) & set(b)
        k, = set(a)-{i}
        l, = set(b)-{i}
        require(i != special, "Ineligible actuator")
        rows.append((i, IDLE, min(k, l), max(k, l)))
        signs.append(1 if k < l else -1)
    require(counts(rows) == integer_bound(d, len(rows), 1), "Price gap")
    return Cycle(d, tuple(e), tuple(rows), tuple(signs))


def decode(design, data, erased):
    """One trial omitted from the data's last axis, other trials in time order.

    Discard any one record if all were delivered. Return a fixed flat
    decision for an invalid decoded clique. Such events require a symbol
    error and so are already covered in the error upper bound.
    """
    N = len(design.edges)
    y = np.asarray(data)
    require(0 <= erased < N and y.shape[-1] == N-1 and np.isfinite(y).all(), "Missing data")
    m = np.arange(erased+1, erased+1+N) % N
    restored = np.roll(y, -erased, axis=-1)*np.asarray(design.signs)[m[:-1]]
    digits = (restored > float(DELTA)/2).astype(np.int8)-(restored < -float(DELTA)/2)
    seq = np.zeros((*digits.shape[:-1], N), dtype=np.int64)
    seq[..., 1:] = -np.cumsum(digits, axis=-1)
    seq -= seq.min(axis=-1, keepdims=True)
    i, j = np.asarray(design.edges)[m].T
    result = np.zeros((*digits.shape[:-1], design.d), dtype=bool)
    for s, (a, b) in enumerate(zip(i, j, strict=True)):
        touched = seq[..., s] == 1
        result[..., a] |= touched
        result[..., b] |= touched
    valid = np.all((result[..., i] & result[..., j]) == seq, axis=-1)
    return result & valid[..., None]


def sample_bound(d):
    """First integer m passing the two-sided per-symbol union bound."""
    if d < 4:
        raise ValueError("Use d >= 4")
    terms = 2*(comb(d, 2)-1)
    m = ceil(ndtri(.05/terms)**2/float(GAMMA))
    lo = terms*tail(m-1)[0]
    hi = terms*tail(m)[1]
    require(hi <= F(1, 20) < lo, "Ambiguous sample threshold")
    return dict(d=d, trials=comb(d, 2), samples=m, upper=float(hi), previous_lower=float(lo))


def audit(d, passive=None):
    """Exhaustion is for validating small instances only."""
    if d > 12:
        raise ValueError("This check enumerates the maps")
    from .proof import proper, signatures
    plan = cycle(d, passive)
    v = ((np.array(proper(d))[:, None] >> np.arange(d)) & 1).astype(bool)
    g = signatures(d, plan.rows)
    for a in range(len(plan.rows)):
        y = np.delete(float(DELTA)*g, a, axis=1)
        require(np.array_equal(v, decode(plan, y, a)), "Path decoding failed")
    return dict(**sample_bound(d), maps=len(v), checks=len(plan.rows)*len(v),
                cost=float(counts(plan.rows)[2]))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("sizes", type=int, nargs="*", default=list(range(4, 13)))
    p.add_argument("--out", type=Path)
    p.add_argument("--compare", type=Path)
    args = p.parse_args()
    rows = [audit(d) if d <= 12 else sample_bound(d) for d in args.sizes]
    if args.compare:
        require(json.loads(args.compare.read_text(encoding="utf8")) == rows, "Cycle mismatch")
    if args.out:
        with args.out.open("x", encoding="utf8") as f:
            json.dump(rows, f, ensure_ascii=False, indent=2)
            f.write("\n")
    print("Sizes:", [r["d"] for r in rows], "Exhaustive map/loss checks:",
          sum(r.get("checks", 0) for r in rows))
    print(rows[-1])
