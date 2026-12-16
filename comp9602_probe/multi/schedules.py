"""Feasible count schedules, an integer impossibility test and a matching construction."""
from functools import lru_cache
from itertools import combinations
from fractions import Fraction
import math

import numpy as np

from .algebra import Action, IDLE, proper, require
from .solve import design_grid

TYPES = ((0, 0), (36, 1), (36, 2), (156, 1), (156, 2))


@lru_cache(maxsize=20)
def totals(N, b, k):
    """Feasible counts by resource type, in deterministic tie order."""
    groups = []
    # Counts in order transfer2, transfer1, single2, single1.
    for u in range(min(N, N*b//156, N*k//2)+1):
        for v in range(min(N-u, N*b//156-u, N*k-2*u)+1):
            cash, read, time = N*b-156*(u+v), N*k-2*u-v, N-u-v
            for y in range(min(time, cash//36, read//2)+1):
                rows = min(time-y, cash//36-y, read-2*y)+1
                groups.extend((time-y-x, x, y, v, u) for x in range(rows))
    groups = np.asarray(groups, dtype=np.int64)
    cost, read = (groups @ np.array(TYPES)).T
    return groups[np.lexsort((read, cost))]


def cat(game):
    return [np.flatnonzero((game.price == cost) & (game.meters == m)) for cost, m in TYPES]


def nearest(game, nums, b, k, N=48):
    """Exact Euclidean nearest counts for any of the policies.

    For each type, successive integer increments have increasing marginal
    squared distances. Tabulate the cheapest prefix costs for 0..N units
    of each type. Then scan only the affordable totals of the five types.
    """
    game.feasible(nums, b, k)
    den = int(nums.sum())
    require(4*den*N*N < 2**63, "Use a wider integer type")
    options = totals(N, b, k)
    costs = np.zeros(len(options), np.int64)
    order = []
    rng = np.random.default_rng([20261216, 9602, 12])
    for t, ids in enumerate(cat(game)):
        if not len(ids):
            costs[options[:, t] > 0] += 4*den*N*N
            order.append(np.array([], dtype=int))
            continue
        ids = rng.permutation(ids)
        step = den*(2*np.arange(N, dtype=np.int64)[:, None]+1) - 2*N*nums[ids]
        rank = np.argsort(step.ravel(), kind="stable")[:N]
        prefix = np.r_[0, np.cumsum(step.ravel()[rank])]
        costs += prefix[options[:, t]]
        order.append(ids[rank % len(ids)])
    result = np.zeros(len(nums), np.int64)
    for ids, count in zip(order, options[np.argmin(costs)]):
        np.add.at(result, ids[:count], 1)
    require(int(result.sum()) == N, "Rounding lost trials")
    game.feasible(result, b, k)
    return result


def balanced(game, b, k):
    """Act as often as possible at the cheaper price, then add second reporters."""
    x = min(1., b/36., float(k))
    y = min(x, k-x)
    w = np.zeros(len(game.price))
    for ids, mass in zip(cat(game), (1-x, x-y, y, 0., 0.)):
        require(not mass or len(ids), "Missing category")
        if mass:
            w[ids] = mass/len(ids)
    return design_grid(game, w, b, k)


def impossible_by_count(d, slots, budget_tenths):
    """Necessary cost in tenths for nonzero separation over all proper groups."""
    edges = math.comb(d, 2)
    need = 18*slots + 120*max(0, edges-slots)
    return need > budget_tenths


def schedule61(active):
    """Twelve laterals, at most one without power control. Exactly 61 slots."""
    active = tuple(sorted(set(active)))
    require(len(active) in (11, 12) and 0 <= active[0] and active[-1] < 12, "Invalid flex")
    a, b = active[:5], active[5:10]
    transfers, used = [], set()
    for j in range(5):
        reporters = tuple(sorted((a[j-1], a[(j+1) % 5])))
        transfers.append(Action(a[j], b[j], reporters))
        for i in (a[j], b[j]):
            used.update(tuple(sorted((i, other))) for other in reporters)
    require(len(used) == 15, "Cycle edges")
    # In the complement, orient each leftover comparison toward its
    # reporting end. Use an eligible universal hub to fix outdegree parity.
    root = active[10]
    groups = {i: [] for i in active}
    for i, j in combinations(range(12), 2):
        if (i, j) in used or (root in (i, j) and i in groups and j in groups):
            continue
        if i in groups:
            groups[i].append(j)
        else:
            groups[j].append(i)
    for i in active:
        if i != root:
            if len(groups[i]) % 2:
                groups[i].append(root)
            else:
                groups[root].append(i)
    singles = [Action(i, -1, tuple(sorted(res[j:j+2]))) for i, res in groups.items()
               for j in range(0, len(res), 2)]
    orders = singles + transfers
    require(len(singles) == 26 and sum(len(x.read) for x in orders) == 61
            and sum(x.price for x in orders) == 1716, "Construction resources")
    return orders + [IDLE]*(48-len(orders))


def schedule96(active):
    """Forty-eight pulses. No pulse contains two singly measured edges.

    Orient the edges on 11 active vertices by a regular tournament and
    give each active vertex its one edge to the last lateral. Repeat two
    or four of the six owned edges. The result uses 36 singletons and
    30 repeated edges, independent of which lateral lacks a device.
    """
    active = sorted(set(active))
    require(len(active) in (11, 12) and 0 <= active[0] and active[-1] < 12, "Invalid flex")
    core = active[:11]
    last = next(iter(set(range(12))-set(core)))
    orders = []
    for i, source in enumerate(core):
        ends = [core[(i+k) % 11] for k in range(1, 6)] + [last]
        pairs = [(0, 4), (1, 5), (0, 2), (1, 3)]
        if i >= 7:
            pairs.append((2, 3))
        orders.extend(Action(source, -1, tuple(sorted((ends[x], ends[y])))) for x, y in pairs)
    return orders


def signature_check(d, schedule):
    """Check the entire superfamily by integer coding and a blockwise Gram test."""
    labels = proper(d)
    acts = [act for act in schedule if act != IDLE]
    s = np.asarray(labels, dtype=np.int64)
    raw, single, transfer, blocks = [], [], [], []
    for act in acts:
        out = (s >> act.up) & 1
        if act.down >= 0:
            out -= (s >> act.down) & 1
        bit = np.column_stack([out*((s >> j) & 1) for j in act.read])
        (single if act.single else transfer).append(bit)
        raw.append(bit)
        m = len(act.read)
        blocks.append(bit@((6*np.eye(m, dtype=int))-(6//(m+1))))
    singles = np.column_stack(single)
    canonical = np.column_stack([singles-singles[:, :1], *transfer])
    unique = len(np.unique(canonical, axis=0))
    # K is block diagonal and three times the dimensionless precision.
    z, Kz = np.column_stack(raw), np.column_stack(blocks)
    active = np.array([act.single for act in acts for j in act.read], dtype=np.int64)
    c = int(sum((3 if len(act.read) == 1 else 4) for act in acts if act.single))
    q = Kz @ active
    diag = c*(z*Kz).sum(axis=1)-q*q
    require(0 < c <= 4*len(acts) and c*c*len(acts)*100 < 2**50, "Unexpected dimensions")
    # Integer-valued dot products fit exactly in a double at these sizes.
    z = z.astype(float)
    Kz = Kz.astype(float)
    best, witness, covered = math.inf, None, 0
    for start in range(0, len(labels), 192):
        idx = np.arange(start, min(start+192, len(labels)))
        cross = c*(z[idx]@Kz.T).astype(np.int64)-np.outer(q[idx], q)
        difference = diag[idx, None]+diag[None, :]-2*cross
        difference[np.arange(len(idx)), idx] = 1 << 60
        sub, j = np.unravel_index(np.argmin(difference), difference.shape)
        if difference[sub, j] < best:
            best = int(difference[sub, j])
            witness = (int(s[idx[sub]]), int(s[j]))
        covered += int(np.sum(difference > 0))-len(idx)
    require(best >= 0 and (best > 0) == (unique == len(labels)), "Code/Gram discrepancy")
    return dict(groups=len(labels), distinct=unique, pairs=math.comb(len(labels), 2),
                positive=covered//2, minimizer=witness, fraction=str(Fraction(best, 3*len(schedule)*c)),
                normalized=float(Fraction(best, 3*len(schedule)*c)))
