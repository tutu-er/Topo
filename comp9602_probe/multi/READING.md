# Reading record for the joint design

The [original reading record](../READING.md) gives the versions, dates,
links and locations for the eight original papers, including Harman and
Müller, Skanda and Lebiedz, Sion, and four distribution-grid studies.
It also identifies the source files for the simulator and initial N6
proposals. Those papers and the following additional passages were
consulted in the body of publicly available full texts. Page numbers
refer to the PDFs linked below. These checks support the specific
statements in the report. They do not establish a priority claim.

## Multiple hypotheses and the meaning of an exponent

* S. Nitinawarat, G. K. Atia and V. V. Veeravalli,
  [Controlled Sensing for Multihypothesis Testing](https://doi.org/10.1109/TAC.2013.2261188),
  IEEE Transactions on Automatic Control 58(10), 2451–2464, 2013.
  [Full text](https://arxiv.org/pdf/1205.0858), p. 4, Theorem 1, (9)
  and the discussion of causal controls.
  For fixed-sample, open-loop testing of specified probability laws,
  optimize the action frequencies against the least favorable pair
  of hypotheses with the pair's Chernoff parameter optimized inside.
  This motivates an all-pairs objective. In the present problem
  each tree has a convex set of possible means. We derive the Gaussian
  bounds for those sets, a fixed rejection margin and two linear
  resource constraints. The exponent concerns predetermined actions.
* A. Goldenshluger, A. Juditsky and A. Nemirovski,
  [Hypothesis testing by convex optimization](https://doi.org/10.1214/15-EJS1054).
  [Full text](https://arxiv.org/pdf/1311.6765), Sec. 2.3.1 and
  pp. 18–19, Sec. 3.2, (26)–(27) and the subsequent decision rule.
  The first passage covers the nearest-points test for two Gaussian
  mean sets. The second combines pairwise tests and allows
  skew-symmetric adjustments. Here a tree must win every comparison
  by a common positive margin. This margin allows abstention.
  The two-sided risk bound counts both errors and abstentions as
  failures. We tabulate them separately on nonlinear AC data.

The literature comparison concerns statistical design, network
identification and pairwise decisions. The reduction by feeder paths,
the classification by actuator availability, the exact reading counts
and their computational checks are developed for this project's
specified family of candidate trees and menu. The binary and expanded
experiments use the same simulated feeder seeds.
