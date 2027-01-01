"""Every setting of PROP: one place, no switch, no environment variable. Each name says its unit.

Kinds of numbers, kept apart:
  settings and limits      what the method, the operator and the market choose;
  decision margins         statistical: how much better one tree must score before it counts as better (units of H);
  solver limits            how far a solve goes: time and gaps. They can decide a result, and the log tells when one did;
  numerical tolerances     rounding only: no conclusion may depend on them.
Not here: what defines a case (its name stands for it: resources/cases.py, units.py), the unit of r and x (stored beside the
settings), and the cuts at the last digits of a matrix, next to the matrix.
Modules read the names here when they use them (config.NAME), so a check can change one for its own run. `record` is what
a row stores and `differences` what its check compares, name by name."""
from __future__ import annotations

import math

# ------------------------------------------------------------------ Algorithm 1
GATE = .01                      # an unmetered load is modelled when its mean power is at least 1% of the metered mean
FIRST_VOTES = 3                 # the pool keeps the lines that at least 3 of the nine builder trees hold
MAX_PASSES = 8                  # passes of the search loop; it ends earlier when a pass changes nothing
ENUMERATE_UP_TO = 9             # children: a node's unions are enumerated up to here, beyond it the node MIQP
MAX_NEW_LINES = 10              # lines that one pass's line generation adds at most
NODE_GAMMA = .5                 # the price of a new line: gamma ln(2^c - c - 2), c its node's children when it was found
PRICED_FROM = 3                 # children: a line of a smaller node has no such price
SWAP_SWEEPS = 3

# ------------------------------------------------------------------ Algorithm 2
NEW_LINE_CHILDREN = 5           # a node with at least this many children also asks for its best new line
VALUE_CNY = 20000.              # the worth of one decided question; psi = VALUE_CNY / M per unit of expected evidence
CAP_KW_PER_CUSTOMER = .2        # the most power an hour's orders move; the sum is rounded to whole kW (orders.cap_kw)
CAP_VERSION = 3                 # of that rule, as rows record it: 1, 2 = a share of the mean demand (earlier runs)
HOURLY_BUDGET_CNY = math.inf    # an operator's optional limits: none
DAILY_BUDGET_CNY = math.inf
SHORTLIST = 6                   # customers whose offers are enumerated for its start
MAX_RESPONSE_PU = .1            # r + x tan(phi) of a line in an order's predicted effect (0.08 ohm): at most this
PRICE_UP, PRICE_DOWN = 1.2, 4.  # CNY / kWh of more and of less consumption
VOLTAGE_BAND_PU = (.96, 1.035)  # for the leader and every open rival
BAND_Z = 2.33                   # the band is narrowed by this many standard deviations of a predicted voltage
TRANSFORMER_PU = 1.             # 200 kVA
KAPPA_MEAN, KAPPA_SD, KAPPA_MOST = 1., 1., 2.       # of the predicted evidence, the share that is real: N(1, 1) on [0, 2]
KAPPA_RIVAL = .5                # the chance that the rival is the better tree when its evidence sums begin
KAPPA_GRID = 401                # points of that share

# ------------------------------------------------------------------ the market and the homes' devices
OFFER_SIZES = 4                 # a participant's offers each way
MIN_OFFER_KW = .01              # the market's resolution: smaller offers are not made
HOMES_TAKE_PART, HOMES_WITH_BATTERY = .4, .25       # of all homes; of those that take part
HOME_BATTERY_KW, HOME_BATTERY_KWH, HOME_BATTERY_START = 3., 6., .5
HOME_LOAD_KW, HOME_LOAD_KWH = 2., 2.                # of a deferrable load
HOME_LOAD_SHARE, HOME_LOAD_PF = .25, .95            # its most, of the home's demand; its power factor
HOME_LOAD_RETURN = .5           # of a deferred energy that comes back in an hour
HOLD_BISECTIONS = 40            # of the largest change a microgrid can hold for the hour

# ------------------------------------------------------------------ decision margins (H)
M = 4.6                         # a question is answered, the leader changes and a line is certified at this margin
PLACE_MARGIN = M+math.log(50)   # the place of an unmetered load is one of about 50, so it needs ln 50 more
POLISH_MARGIN = 1e-3            # the polish moves a meter for more than this: no statistical meaning, it ends the loop

# ------------------------------------------------------------------ solver limits
FIRST_SECONDS = 3600.           # the first tree MIQP
NODE_SECONDS = 3600.            # a node MIQP of the search
RESELECT_SECONDS = 60.          # the tree MIQP of the Re-selection
START_SECONDS = 5.              # a start's first local search (twice as long above LARGE_N customers)
LARGE_N = 35
TEST_SECONDS = 60.              # a node MIQP of the questions and of the certificate
TREE_GAP, TREE_GAP_ABS = 1e-4, 1e-7     # the tree MIQP's gaps (crit); the node MIQP's relative gap is TREE_GAP too. On the
                                # evaluated cases 1e-4 of the score is 0.4 to 0.7 H: a "proved" tree is the best one up to that
ORDER_SECONDS = 20.             # the order MIQP ...
ORDER_GAP = .01                 # ... or within 1% of its bound
ORDER_CUTS, ORDER_ROUNDS = 40, 12       # its first tangents per question, and its rounds of further ones
SOLVER_SEED = 7
SOLVER_THREADS = 1

# ------------------------------------------------------------------ numerical tolerances
BOUND_SLACK = 1.05              # a computed bound of a line's r or x is widened by this factor before it is used
PRICING_TOL = 1e-7              # crit (H = crit N / 2): a generated or swapped line lowers the score by more than this
SEARCH_TOL = 1e-12              # crit: a local search step, a union search step of a test, the Re-selection's tree
DUAL_TIE = 1e-9                 # H: DUAL takes the leader's tree only when it scores lower by more than this
CLAIM_TOL = 1e-5                # relative: a bound above a known value by more than this is a solver fault
BOX_TOL = 1e-6                  # relative: a bounded fit against the objective that the solver reports
RHAT_TOL = 1e-4                 # relative: the same for the builders' path matrix (sound answers had at most 3e-6)
COST_TOL = 1e-9                 # CNY, and ...
POWER_TOL = 1e-12               # ... pu: a spending rule's order against its limits
SPEND_TOL = 1e-6                # CNY: a smaller budget buys nothing
EXC_POWER_TOL_KW, EXC_COST_TOL_CNY, EXC_SOLVER_TOL, EXC_CUTS = 1e-3, 1e-2, 1e-9, 50     # EXC's two MILPs
HOLD_TOL_KW = 1e-7              # an offer is held when it is delivered within this in every quarter-hour
LIMIT_TOL = 1e-9                # kW, kWh: the counters of limits reached or passed
AT_CAP_KW = 1e-3                # an hour's orders are at the cap when within 1 W of it, over it only beyond 1 W

NAMES = tuple(k for k in dict(globals()) if k.isupper())


def record():
    """The settings as a row stores them (an unlimited budget as None, for JSON)."""
    plain = lambda v: None if v == math.inf else list(v) if isinstance(v, tuple) else v
    return {k: plain(globals()[k]) for k in NAMES}


def differences(stored):
    """What differs between a row's stored settings and these: ['NAME: stored, here'], a missing or unknown name too."""
    mine = record()
    return [f"{k}: {stored.get(k, 'missing')}, here {mine.get(k, 'unknown')}" for k in sorted({*mine, *stored})
            if k not in stored or k not in mine or stored[k] != mine[k]]
