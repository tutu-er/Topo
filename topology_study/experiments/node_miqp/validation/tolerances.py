"""Every tolerance that the readings use, in one place, and never mixed up with a decision margin. Plain Python.

A NUMERICAL tolerance says when two numbers are the same number (rounding, a solver's feasibility tolerance). It must be far below anything that matters, and no result may depend on it.
A DECISION margin says when a difference counts. It is part of the method or of a rule fixed before the runs. It is never used to compare stored numbers."""

NUMERICAL = {
    "DUAL_TIE": (1e-9, "H", "the day end keeps the Leader's search only if its score is lower by more than this (leader_fixed.DUAL_TIE); at a tie the search from new trees is the result"),
    "STORED": (5.01e-4, "H", "half a unit of the third decimal: how far a score printed with 3 decimals (why.H, H_N, H_L) may be from the full-precision one (runs[...].H)"),
    "CAP_KW": (1e-3, "kW", "an hour's order is at the cap, or above it, only beyond this. The order problem's feasibility tolerance is 1e-6 pu = 1e-4 kW a constraint; the largest excess stored is 1.9e-4 kW"),
    "CNY": (5e-3, "CNY", "two sums of money are the same"),
    "KWH": (1e-3, "kWh", "two sums of energy are the same"),
    "COUNT": (1e-9, "customers", "better, worse or equal in a paired comparison of (averaged) whole numbers")}
DECISIONS = {
    "m": (4.6, "H", "ln 100: a question is closed and a line certified when every alternative is worse by this (probe_cert.M)"),
    "spend matched": (.95, "ratio", "RAND-H and RAND-F spend as much as PROP if the median ratio of settled money is at least this (gate D6)"),
    "psi insensitive": (.5, "points", "PLAN_AB.md, PLAN_REMAINING.md: the value of the evidence does not matter if both intervals lie within this"),
    "not worse": (5, "customers of 996", "PLAN_CL81.md: the adopted settings may misplace this many more on seed 81"),
    "ahead": (3., "points", "the real feeders' rules: a gain counts from here")}

DUAL_TIE, STORED, CAP_KW, CNY, KWH, COUNT = (NUMERICAL[k][0] for k in ("DUAL_TIE", "STORED", "CAP_KW", "CNY", "KWH", "COUNT"))
