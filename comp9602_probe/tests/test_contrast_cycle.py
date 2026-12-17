from itertools import combinations

import numpy as np
import pytest

from contrast.cycle import audit, cycle, decode, sample_bound
from contrast.design import counts, integer_bound
from contrast.proof import signatures


def test_cycle_and_sample_enclosure():
    for d in (4, 6, 8, 12):
        a = audit(d, passive=d//2)
        assert a["checks"] == (2**d-d-1)*d*(d-1)//2
        assert a["upper"] <= .05 < a["previous_lower"]
    assert sample_bound(12)["samples"] == 8709
    with pytest.raises(ValueError):
        cycle(3)


def test_index_conventions_and_single_path():
    for d in range(4, 15):
        for v in (0, 1, d-1):
            plan = cycle(d, v)
            assert set(plan.edges) == set(combinations(range(d), 2))
            assert all(row[0] != v for row in plan.rows)
            assert counts(plan.rows) == integer_bound(d, len(plan.rows), 1)
            a = (1 << v)+(1 << ((v+1) % d))
            truth = np.array([(a >> i) & 1 for i in range(d)], dtype=bool)
            g = signatures(d, plan.rows, [a])[0]
            for k in (0, len(plan.rows)//2, len(plan.rows)-1):
                y = np.delete(g, k)*.00015
                np.testing.assert_array_equal(decode(plan, y-.000074, k), truth)
                np.testing.assert_array_equal(decode(plan, 4*y+.000074, k), truth)
            assert not np.any(decode(plan, np.zeros(len(g)-1), 0))
