# A fixed-horizon follow-up to the primary grid

## Why this additional calculation

The [protocol](PROTOCOL.md) fixes a continuous sufficient design problem
with a Gaussian row-sum bound. In the four full-list histories, even its
small continuous certificate gap leaves a statistical gap. A 48-trial
plan also has to measure whole pairs. This follow-up asks for the exact
integer sample requirement when each of the 4,083 trees must be
declared correctly with probability at least 0.95. It keeps the 48
paired experiments, the full 96 remote readings, the CNY 172.8 cap and
the frozen stimulus menu. A plan can use fewer readings or spend less.
There is no rejection cost or positive rejection margin. The controller
commits to a single plan before observing any of its measurements.
Randomized tests of those measurements are allowed. All conclusions
condition on the historical sets and the common-covariance Gaussian
model. K counts independent observations per meter per window.

## Discovery and verification

1. On the old 96-slot schedule, a minimum-distance calculation cannot
   show how to divide probability of failure among 4,082 competitors.
   Star tests show a resource bottleneck at the flat tree and at least
   36 two-lateral alternatives. A first lower bound ruled out K=3118.
   An exploratory solver for the all-pairs **sufficient** rows on this
   fixed schedule gave about 3304 samples before rounding, still well
   above this bound. Direct inequalities conditional on beating the
   flat tree gave a candidate near 3150. These preliminary calculations
   informed the proof search. They are not used as certificates.
2. Weight false declarations under the flat tree by a common price.
   Bound the resulting optimal likelihood assignment by integration,
   retaining collisions among high likelihoods. The price can be any
   positive number. The equal-distance scalar approximation suggested
   a log price near 3.07. The final test at exactly 3.07 excludes
   3135 samples for every plan. This calculation uses only 67 trees.
3. A group of three laterals with three single hits can be a close
   rival. To avoid that pattern choose a triangle-free graph of 36
   single hits. This forces a complete balanced bipartite graph on
   twelve vertices. Give every edge within a part two hits. The
   clustered construction puts both single hits on a pulse together.
   The primary construction pairs a single with a repeated edge.
   Both constructions accommodate any one missing actuator.
4. Tune three biases relative to the flat tree using only Gaussian
   distances. For given penalties on the repeated edges and larger
   groups the flat row is decreasing in the single-hit penalty.
   Use that row near equality, then check the singleton, repeated
   and remaining rows. During development, target counts and trial
   penalties were adjusted after examining these inequalities.
   The final rational penalties are 3.067, 10.3, 12 for the primary
   plan and 3.0691, 9.4, 11.5 for the clustered one. These are feasible
   witnesses. Their uniqueness or individual optimality is immaterial.
   No AC labels or AC replay outcomes enter this calculation.
5. After optimizing the biases, bound the best performance at zero
   bias over *all* feasible schedules using the flat law. The primary
   plan attains the resulting second optimum with equal offsets.
   A zero-offset rule selects the nearest simultaneous representative
   in whitened Euclidean distance. Different estimators, adaptive
   actions and lotteries over plans do not belong to this comparison.

Proof details appear in the Chinese mathematical supplement. The proof
uses the certificate at the proposed optimum and an impossibility test
at the preceding integer. Less information can always be simulated
from a higher precision Gaussian measurement by adding independent noise.
For the equal-offset rule the projected Gaussian event thresholds
increase with the square root of the precision.

## What to rerun

From the project root, use the frozen environment and input subset.

    python -m multi.full runs/full
    python -m multi.sweep runs runs/sweep --workers 4
    python -m joint.horizon runs
    python -m joint.horizon runs --verify

Use a fresh output directory for the first three commands. The verifier
also works with the archived records. The program [horizon.py](horizon.py)
checks input versions, historical eligibility and the correspondence
to each actuator set. [converse.py](converse.py) is independent of the
proposed schedules. [sharp.py](sharp.py) computes exact integer contrast
lengths, interval normal tails, conditional integrals and all 4,083 risk
bounds. The four 12-lateral cases use the same graph by relabeling.
[sharp_check.py](sharp_check.py) independently rebuilds all distances
from masks and hit counts, checks each row by numerical integration and
evaluates the likelihood integral with Owen's T function.

An initial cross-check demanded agreement of approximate and
outward-rounded row sums within 0.00000000005. One difference was
0.0000000000524 at the flat tree. Integer pair coefficients matched.
The table resolution was increased from 10^14 to 10^15 units per
probability and the original comparison threshold was retained.
This affects only upward rounding. The feasibility target stays 0.05.
