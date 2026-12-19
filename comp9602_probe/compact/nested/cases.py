"""The small layouts follow Topo seed 21. All extra splits, prices and noise are synthetic."""

import numpy as np

from design import Feeder

CASES = ("six", "ten", "depth1", "depth2", "depth3", "depth4", "depth5", "mixed", "ragged")


def levels(k, depth):
    """Successively halve the ordered leaves, stopping before the singletons."""
    return [g for j in range(depth) for g in np.array_split(np.arange(k), 2**j)]


def benchmark(name):
    if name == "six":
        return Feeder([[0, 1]], [2, 1], np.eye(2) + np.ones((2, 2)))
    if name == "ten":
        return Feeder(levels(4, 2), [2, 2, 1, 1], np.eye(4) + np.ones((4, 4)))
    if name not in CASES:
        raise ValueError(f"Choose a case in {CASES}")
    rng = np.random.default_rng(96020)
    price = np.round(np.geomspace(1, 9, 32), 6)
    variance = rng.permutation(price)
    if name == "mixed":
        price = rng.permutation(price)
    depth = int(name[-1]) if name.startswith("depth") else 3
    groups = levels(32, depth)
    if name == "ragged":
        # A nonbinary root, unequal subtrees and one additional level on the right.
        groups = [
            range(32),
            range(7),
            range(7, 20),
            range(20, 32),
            range(7, 12),
            range(12, 20),
            range(20, 29),
            range(20, 24),
        ]
    return Feeder(groups, price, np.diag(variance) + np.ones((32, 32)) / 8)
