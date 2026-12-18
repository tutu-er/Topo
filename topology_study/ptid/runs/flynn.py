"""Flynn, Pengwah, Razzaghi & Andrew (2023) as a passive baseline (P0, D21), built from the spec
experiments/node_miqp/diagnostics/flynn_spec.md (commit 3dc0dc1); section numbers below are the spec's.

Sources: neither F23 (IEEE Trans. Smart Grid 14(5):3850-3861, 2023) nor its predecessor P22 (Pengwah et al., IEEE Syst.
J. 16(4):5708-5719, 2022) is legitimately open; the method is rebuilt from two open texts by co-authors: FG24 (Fang et
al., IJEPES 158:109949, 2024, CC BY) and FT26 (L. Fang's PhD thesis, Univ. Melbourne, 2026). Elements no open text
fixes are the spec's "R" items (Section 12) and the numerical floor below.

Arms:
  flynn      the published algorithm with its own estimate of the transformer-voltage steps (Section 3);
  flynn_v0   labelled sensitivity: the measured PCC voltage steps replace the estimate, no alpha term (Section 9).
Steps (run): U = sqrt(V0sq - Y), a = P/U, b = Q/U, consecutive differences (Section 7); one Gurobi program for the
symmetric sensitivities R, X >= 0 with R_ii >= R_ij and nonnegative distances (Section 3); distances (Section 4);
recursive grouping with last-in-first-out backtracking, a library of at most N_CANDIDATES trees (Section 5); four
figures of merit per candidate and the selection (Section 6). Deterministic (no random numbers; Gurobi on one thread).

The program is the spec's (Section 3) in a compact but equal form (fit_form): the n (T - 1) residual rows are not
given to Gurobi as variables (every two of them share an unknown, so the barrier's normal matrix was dense in n (T - 1):
213 s for flynn_v0 on a 52-meter case); the QP gets the Hessian of ||e||^2 itself, the cone program a factor F of it
with the fewest rows; (C3) is implied by (C2) and not passed. The same minimiser (checked: equal objectives to 1e-9 and
equal libraries on seed 81's A1_0), a quarter of the time.

Defaults (the "original" rows): ALPHA, KAPPA, EPS_R, N_CANDIDATES, WALL_S, BETA (Section 8). Of these only KAPPA is
F23's own published value; ALPHA and N_CANDIDATES are Fang's values when he ran F23; EPS_R (unpublished, set to 0),
WALL_S and BETA (the published weights are fitted and not open) are ours (R). Tuning parameters (the "calibrated" rows,
D21: fixed on seeds 81-83 only): params = dict(eps_r=..., alpha=..., beta=...), eps_r as a fraction of the median
fitted root depth R_ii (0 = the original 0 pu), alpha for flynn only, beta four selection weights on the library's
z-scored features (fit_beta). kappa, the cap and the wall guard are not tuned.

Pair rule (Section 5.1; spec Section 12 item 6, no open text settles it): GLOBAL (the arms' rule) takes the smallest
error over every valid decision of every pair (FT26 3.2.1's rule, which that section says F23 shares), with s never a
sibling; LAMBDA (a labelled sensitivity, never an arm's row) is FT26 2.5.4's dedicated wording: the pair with the
smallest Lambda_ij = Tsib, then parent-child if Tpar <= Tsib, with s allowed as a sibling (the invalid set of FG24 3.1
and FT26 3.2.1 holds only "a leaf as parent, s as child"; FT26 Fig. 3.1 merges s as a sibling) and the tree re-rooted
at s. The two give different trees on our data. Either rule reads decisions involving s, whose errors move with the
common offset of R (Section 3, unidentifiable: FT26 Theorem 5.1), so the trees depend on how the program sets it.

Numerical floor (an implementation detail no text fixes; R): FLOOR times the median fitted root depth. Decisions whose
errors differ by no more than it are ties (broken by the spec's key), a branch no longer than eps_r plus it is "too
short" (restriction 3), and an alternative is reserved only when both errors exceed it. With noisy data it moves
nothing (errors differ by far more); with exact tree metrics it makes the rule's exact-arithmetic answer the one taken.

Identifiability guard (ours; R; F23 states no such check): meters whose (dP/U, dQ/U) steps are collinear or zero are
listed with their kind and the meter pairs whose R_ij the data cannot fix (identifiable); the run goes on, as F23
would, unless no pair is fixed (e.g. one power factor at every meter, or constant data): then ValueError
(run_baseline: status "failed"; tables count it as "failed (guard)", not as a failure of F23).

Reuse (calibration): library(..., fitted=out) takes R, X, delta from an earlier library() result of the same data,
arm and alpha and skips the program (eps_r, beta and the pair rule only change the grouping and the selection).
"""
from __future__ import annotations

from time import perf_counter

import gurobipy as gp
import numpy as np
from scipy import sparse
from scipy.linalg import lapack, solve_triangular

from ptid.method.builders import tree_family
from ptid.method.model import env
from ptid.method.sets import lines_of

ALPHA = .01            # transformer-voltage penalty (FG24 4.1, FT26 4.3.1: Fang's run of F23; FT26 2.5.1 "about 0.01")
KAPPA = 10.            # backtracking ratio (FT26 2.5.4: P22 and F23)
EPS_R = 0.             # minimum sibling branch, fraction of the median root depth (R: an input of P22's Algorithm 1
#                        and F23's restriction 3, its value unpublished; 0 = no minimum beyond FLOOR, NOT a published value)
N_CANDIDATES = 500     # candidate cap (FT26 3.6.1: Fang's cap, applied to F23 too); F23's own: none known
WALL_S = 600.          # wall guard of the grouping per case-point (R)
BETA = (1., 0., 0., 0.)  # selection weights on (F_sen, F_mea, F_pro, F_cor): the smallest sensitivity-fit error (R)
FEATURES = ("sen", "mea", "pro", "cor")
FLOOR = 1e-9           # the numerical floor, relative to the median fitted root depth (R)
BARRIER = dict(BarConvTol=1e-10, BarQCPConvTol=1e-8)   # Gurobi barrier tolerances of the program (spec Section 10
# has 1e-9 for the cone program: on seed 81's N0_0 at 8 days it stalled, 49 iterations and 314 s, where 1e-8 took 17
# iterations and 100 s for the same library and tree)
DEFAULTS = dict(alpha=ALPHA, eps_r=EPS_R, beta=BETA, kappa=KAPPA, n_candidates=N_CANDIDATES, wall_s=WALL_S)
TUNABLE = ("eps_r", "alpha", "beta")
SIB, PAR, END = "sib", "par", "end"
GLOBAL, LAMBDA = "global", "lambda"    # pair rules (module docstring): the arms' rule and the labelled sensitivity
RULES = (GLOBAL, LAMBDA)


def settings(params=None, known_v0=False):
    """The arm's parameters: the defaults, with params (tuning parameters only) applied; ValueError for anything else."""
    p = dict(DEFAULTS)
    if params is not None and not isinstance(params, dict):
        raise ValueError(f"Flynn's params must be a dict of {TUNABLE}, not {type(params).__name__}")
    for key, value in (params or {}).items():
        if key not in TUNABLE:
            raise ValueError(f"Flynn's tuning parameters are {TUNABLE}, not {key!r}")
        if key == "alpha" and known_v0:
            raise ValueError("flynn_v0 has no alpha (the PCC voltage steps are measured)")
        try:
            p[key] = tuple(float(x) for x in value) if key == "beta" else float(value)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"bad Flynn parameter {key}={value!r}: {exc}") from None
    if len(p["beta"]) != len(FEATURES) or not np.all(np.isfinite(p["beta"])) or not 0 <= p["eps_r"] < np.inf \
            or not 0 < p["alpha"] < np.inf:
        raise ValueError(f"bad Flynn parameters {p} (beta: four finite weights; eps_r >= 0; alpha > 0, which bounds "
                         f"the common offset of R, X)")
    if known_v0:
        p["alpha"] = None
    return p


# ------------------------------------------------------------------ Section 7: the paper's quantities from ours
def inputs(P, Q, Y, V0sq):
    """U = |V| = sqrt(V0sq - Y), a = P / U, b = Q / U (theta_v = 0: the in-phase and quadrature currents), V0."""
    v_sq = V0sq[:, None]-Y
    if np.any(v_sq <= 0) or np.any(V0sq <= 0):
        raise ValueError("nonpositive measured squared voltage")
    U = np.sqrt(v_sq)
    return U, P/U, Q/U, np.sqrt(V0sq)


def differences(U, a, b, V0):
    """Consecutive differences (T - 1 rows)."""
    return tuple(np.diff(x, axis=0) for x in (U, a, b, V0))


GUARD = "unidentifiable sensitivities"      # the guard's error text (tables: "failed (guard)")
RATIO_TOL = 1e-9                             # two fixed ratios Q/P are the same within this relative tolerance (R)


def identifiable(da, db, diagnostics):
    """Which R entries the steps fix (an exact-collinearity check, assuming the meters' steps are otherwise linearly
    independent; the factor's null_dimension in the diagnostics is the general count for flynn). A meter is collinear
    when the 2 x 2 Gram of its (da_j, db_j) is singular: kind "constant" (no steps), "no_q" (db_j = 0), "no_p" (da_j =
    0) or "ratio" (db_j = k_j da_j, k_j != 0: a fixed power factor). R_ij (i != j) appears in meter i's equation with
    da_j and in meter j's with da_i: as R_ij + k_j X_ij and R_ij + k_i X_ij when the meters are collinear, so the two
    together fix R_ij unless i and j share a nonzero k (k = inf for "no_p"), or one of them is "constant" and the other
    collinear (then R_ij appears in one equation only, with X_ij); with k = 0 ("no_q") R_ij itself is fixed. A collinear
    meter's own R_jj is open: that shifts all of meter j's distances by one amount; Tsib, Tpar and the new distances of
    the other nodes do not read it, restriction 3's near/far choice and the clip at 0 of a new node's distance to j do.
    The meters (collinear_meters, collinear_kinds) and the unfixed pairs (unidentified_pairs) are listed and the run goes
    on, as F23 would; when no pair is fixed (every meter collinear and every pair unfixed: one power factor at every
    meter, or constant data) no distance on R is identified: ValueError (run_baseline: status "failed")."""
    n = da.shape[1]
    conditions, collinear, kinds = [], [], {}
    for j in range(n):
        z = np.column_stack((da[:, j], db[:, j]))
        with np.errstate(all="ignore"):
            cond = np.linalg.cond(z.T@z) if np.any(z) else np.inf
        conditions.append(float(cond) if np.isfinite(cond) else None)
        if not np.isfinite(cond) or cond >= 1/np.finfo(float).eps:
            collinear.append(j)
            na, nb = float(np.linalg.norm(da[:, j])), float(np.linalg.norm(db[:, j]))
            if na == 0.:
                kinds[j] = ("constant", None) if nb == 0. else ("no_p", np.inf)
            elif nb <= 1e-12*na:
                kinds[j] = ("no_q", 0.)
            else:
                kinds[j] = ("ratio", float(da[:, j]@db[:, j])/na**2)

    def unfixed(i, j):
        (ki, ri), (kj, rj) = kinds[i], kinds[j]
        if "constant" in (ki, kj):
            return True
        if ki != kj or ki == "no_q":
            return False
        return ki == "no_p" or abs(ri-rj) <= RATIO_TOL*max(abs(ri), abs(rj))
    pairs = [[i, j] for a, i in enumerate(collinear) for j in collinear[a+1:] if unfixed(i, j)]
    diagnostics.update(collinear_meters=collinear, collinear_kinds={j: k for j, (k, _) in kinds.items()},
                       collinear_ratios={j: r for j, (k, r) in kinds.items() if k == "ratio"},
                       unidentified_pairs=pairs, max_step_condition=max((c for c in conditions if c is not None),
                                                                        default=None))
    if len(collinear) == n and len(pairs) == n*(n-1)//2:
        raise ValueError(f"{GUARD}: every meter's P/U and Q/U steps are zero or proportional with one ratio, so no "
                         f"R_ij is fixed by the data")


# ------------------------------------------------------------------ Section 3: the sensitivity program (Gurobi)
STATUS = {getattr(gp.GRB, s): s for s in ("OPTIMAL", "SUBOPTIMAL", "NUMERIC", "INFEASIBLE", "INF_OR_UNBD", "UNBOUNDED",
                                          "TIME_LIMIT", "ITERATION_LIMIT", "INTERRUPTED")}


def positions(n):
    """pos[i, j]: the place of R_ij (= R_ji) in the upper triangle (diagonal included); and its length k."""
    ii, jj = np.triu_indices(n)
    pos = np.empty((n, n), int)
    pos[ii, jj] = pos[jj, ii] = np.arange(len(ii))
    return pos, len(ii)


def fit_form(dU, da, db, dVs):
    """The fit term ||e||_F^2 / sy^2 as the quadratic x'Hx - 2h'x + c0 in the scaled unknowns x = (R' upper triangle,
    X' upper triangle, and for flynn d' = delta / sy), with R = (sy / sa) R', X = (sy / sb) X' (sy, sa, sb the rms of
    dU, da, db: coefficients near 1). Meter i's residuals are e_i / sy = d' - c_i - Z r_i with Z = [da / sa, db / sb]
    the same for every meter and r_i meter i's row of (R', X') (symmetry by the parametrisation), c = dU / sy (flynn)
    or (dU - dVs) / sy (flynn_v0, no d'). Built meter by meter from Z'Z: the same quadratic as stacking the n (T - 1)
    residual rows, without them (their normal matrix would be dense in n (T - 1))."""
    T1, n = dU.shape
    rms = lambda x: float(np.sqrt(np.mean(np.square(x)))) or 1.
    sy, sa, sb = rms(dU), rms(da), rms(db)
    Z = np.hstack((da/sa, db/sb))
    c = (dU if dVs is None else dU-np.asarray(dVs, float)[:, None])/sy
    pos, k = positions(n)
    N = 2*k+(T1 if dVs is None else 0)
    H, h, ZtZ = np.zeros((N, N)), np.zeros(N), Z.T@Z
    for i in range(n):
        idx = np.concatenate((pos[i], k+pos[i]))
        H[np.ix_(idx, idx)] += ZtZ
        h[idx] -= Z.T@c[:, i]
        if dVs is None:
            H[idx, 2*k:] -= Z.T
    if dVs is None:
        H[2*k:, :2*k] = H[:2*k, 2*k:].T
        H[2*k:, 2*k:] = n*np.eye(T1)
        h[2*k:] = c.sum(1)
    return H, h, float(np.sum(c*c)), pos, k, (sy, sa, sb)


def factor(H, h, c0):
    """F (r x N, sparse) and g with x'Hx - 2h'x + c0 = ||F x - g||^2 + r0: pivoted Cholesky P'HP = U'U (LAPACK dpstrf,
    its default rank tolerance; H is singular for flynn: adding a constant to every R entry, or to every X entry, with
    the matching change of delta leaves every residual unchanged), U'g = P'h on the first r rows, r0 = c0 - ||g||^2.
    r is the fewest rows any such F can have, so the cone's normal matrix is r x r."""
    U, piv, rank, info = lapack.dpstrf(H, lower=0)
    if info < 0:
        raise RuntimeError(f"dpstrf: argument {-info} illegal")
    order = piv[:len(H)]-1
    Ur = np.triu(U[:rank])
    hp = h[order]
    g = solve_triangular(Ur[:, :rank], hp[:rank], trans="T", lower=False)
    F = sparse.csr_matrix(Ur)
    F.indices = order[F.indices]
    F.has_sorted_indices = False
    F.sort_indices()
    return F, g, float(c0-g@g), dict(rank=int(rank), null_dimension=int(len(H)-rank),
                                     range_residual=float(np.linalg.norm(Ur.T@g-hp)/max(np.linalg.norm(hp), 1e-300)))


def order_constraints(n, pos, k):
    """(C2) R_ii - R_ij >= 0 for i != j, the same for X: G z >= 0. (C3) R_ii + R_jj - 2 R_ij >= 0 is the sum of the
    two C2 rows (i, j) and (j, i), so it holds on exactly the same feasible set; its rows are not given to Gurobi (they
    added half again to the barrier's factor work and change neither the feasible set nor the minimiser)."""
    i, j = np.nonzero(~np.eye(n, dtype=bool))
    r = np.arange(2*len(i))
    rows = np.repeat(r, 2)
    cols = np.concatenate([np.column_stack((off+pos[i, i], off+pos[i, j])).ravel() for off in (0, k)])
    vals = np.tile([1., -1.], len(r))
    return sparse.csr_matrix((vals, (rows, cols)), shape=(len(r), 2*k))


def sensitivity(dU, da, db, alpha, dVs, diagnostics):
    """R, X (n x n, symmetric) and the transformer-voltage steps delta (T - 1).

    flynn (dVs None): minimise ||e||_F + alpha ||delta||_2 (FT26 eq. 2.41; unsquared norms: a second-order-cone
    program), e_ti = delta_t - dU_ti - sum_j (da_tj R_ji + db_tj X_ji). flynn_v0 (dVs = the measured PCC steps):
    delta = dVs and minimise ||e||_F^2 (a QP; the same minimiser). Constraints C1-C3 (FT26 eq. 2.35-2.37; C1 as
    bounds, C2 as rows, C3 implied by C2), symmetry by the parametrisation. Both in the scaled unknowns of fit_form: the
    QP with its Hessian H given to Gurobi, the cone
    program with ||e|| / sy = ||(F x - g, sqrt(r0))|| (factor). Barrier on one thread, no crossover; status NUMERIC:
    solved once more with NumericFocus 3; any status other than OPTIMAL or SUBOPTIMAL raises RuntimeError (the run is
    then reported failed). fit_check: Gurobi's objective against the one recomputed from the residuals of R, X, delta,
    relative to the objective at R = X = delta = 0."""
    t0 = perf_counter()
    T1, n = dU.shape
    known = dVs is not None
    H, h, c0, pos, k, (sy, sa, sb) = fit_form(dU, da, db, dVs)
    G = order_constraints(n, pos, k)
    prog = diagnostics.setdefault("program", {})
    prog.update(kind="QP" if known else "SOCP", unknowns=len(H), order_rows=int(G.shape[0]),
                scale=dict(dU=sy, da=sa, db=sb))
    if not known:
        F, g, r0, info = factor(H, h, c0)
        H = h = None                                        # dense N x N: freed before Gurobi builds its own copy
        prog.update(factor=info, factor_nonzeros=int(F.nnz), constant_r0=r0)
        if r0 < 0:
            if r0 < -1e-8*max(c0, 1.):
                raise RuntimeError(f"Flynn's cone program: negative constant {r0} (factor inconsistent)")
            r0 = 0.
    with gp.Model(env=env()) as m:
        m.Params.Threads, m.Params.Method, m.Params.Crossover = 1, 2, 0
        for key, value in BARRIER.items():
            m.setParam(key, value)
        if known:
            z = m.addMVar(2*k, lb=0.)                                                  # (C1)
            m.addConstr(G@z >= 0.)                                                     # (C2); (C3) implied
            Hs = sparse.csr_matrix(H)
            prog["hessian_nonzeros"] = int(Hs.nnz)
            m.setObjective(z@Hs@z-2*h@z+c0, gp.GRB.MINIMIZE)
        else:
            lb = np.concatenate((np.zeros(2*k), np.full(T1, -np.inf)))
            x = m.addMVar(2*k+T1, lb=lb)                                               # (C1) on R, X; d free
            z, d = x[:2*k], x[2*k:]
            m.addConstr(G@z >= 0.)                                                     # (C2); (C3) implied
            w = m.addMVar(F.shape[0], lb=-np.inf)
            m.addConstr(F@x-w == g)
            rest = m.addMVar(1, lb=np.sqrt(r0), ub=np.sqrt(r0))                       # the part no x can fit
            u, v = m.addMVar(1, lb=0.), m.addMVar(1, lb=0.)
            m.addConstr(w@w+rest@rest <= u@u)                                          # ||e|| / sy <= u
            m.addConstr(d@d <= v@v)                                                    # ||delta|| / sy <= v
            m.setObjective(u.sum()+alpha*v.sum(), gp.GRB.MINIMIZE)
        m.optimize()
        prog["retried_numeric"] = False
        if m.Status == gp.GRB.NUMERIC:
            prog["retried_numeric"] = True
            m.reset()
            m.Params.NumericFocus = 3
            m.optimize()
        prog.update(status=int(m.Status), status_name=STATUS.get(m.Status, str(m.Status)),
                    bar_iterations=int(m.BarIterCount), solve_seconds=float(m.Runtime))
        if m.Status not in (gp.GRB.OPTIMAL, gp.GRB.SUBOPTIMAL):
            raise RuntimeError(f"Flynn's sensitivity program ended with status {prog['status_name']}")
        try:
            prog["max_violation"] = float(m.MaxVio)
        except (AttributeError, gp.GurobiError):
            prog["max_violation"] = None
        prog["objective_scaled"] = float(m.ObjVal)
        zz = np.array(z.X)*np.concatenate((np.full(k, sy/sa), np.full(k, sy/sb)))
        delta = np.asarray(dVs, float) if known else sy*np.array(d.X)
    R, X = np.zeros((n, n)), np.zeros((n, n))
    ii, jj = np.triu_indices(n)
    R[ii, jj] = R[jj, ii] = zz[:k]
    X[ii, jj] = X[jj, ii] = zz[k:]
    e = delta[:, None]-dU-da@R-db@X
    depth = np.diag(R)
    fit = float(np.linalg.norm(e))
    objective = fit**2/sy**2 if known else (fit+alpha*float(np.linalg.norm(delta)))/sy
    scale_depth = max(float(np.median(depth)), 1e-300)
    off = ~np.eye(n, dtype=bool)
    c3 = min(float((np.diag(S)[:, None]+np.diag(S)[None, :]-2*S)[off].min()) for S in (R, X)) if n > 1 else 0.
    prog.update(fit_error=fit, delta_norm=float(np.linalg.norm(delta)),
                fit_check=abs(objective-prog["objective_scaled"])/max(c0 if known else np.sqrt(c0), 1e-300),
                min_R_over_median_depth=float(R.min()/scale_depth), min_C3_over_median_depth=c3/scale_depth,
                seconds=perf_counter()-t0)
    return R, X, delta


# ------------------------------------------------------------------ Section 4: distances
def distances(R, X):
    """Dr, Dx over (s, meters): D_ss = 0, D_si = S_ii, D_ij = S_ii + S_jj - 2 S_ij; index 0 = s."""
    out = []
    for S in (R, X):
        n = len(S)
        d = np.diag(S)
        D = np.zeros((n+1, n+1))
        D[0, 1:] = D[1:, 0] = d
        D[1:, 1:] = d[:, None]+d[None, :]-2*S
        np.fill_diagonal(D, 0.)
        out.append(D)
    return out


# ------------------------------------------------------------------ Section 5: recursive grouping with backtracking
def node_of(index, n):
    """Matrix index -> node id: 0 -> s (-1), 1..n -> meters 0..n-1, n+1, n+2, ... -> hidden -2, -3, ..."""
    return index-1 if index <= n else n-1-index


def rerooted(edges, root=0):
    """The same undirected edges [(u, v, dr, dx)] oriented away from root (breadth first, in list order)."""
    adjacent = {}
    for u, v, dr, dx in edges:
        adjacent.setdefault(u, []).append((v, dr, dx))
        adjacent.setdefault(v, []).append((u, dr, dx))
    out, seen, queue = [], {root}, [root]
    while queue:
        u = queue.pop(0)
        for v, dr, dx in adjacent.get(u, []):
            if v not in seen:
                seen.add(v)
                queue.append(v)
                out.append((u, v, dr, dx))
    return out


def grouping(Dr, Dx, n, kappa=KAPPA, eps_r=0., n_max=N_CANDIDATES, wall=WALL_S, floor=None, diagnostics=None,
             copy_state=False, rule=GLOBAL):
    """The candidate library (Section 5): P22's recursive grouping (FT26 Algorithm 1) with F23's restrictions (a meter
    is never a parent, s never a child; new distances clipped at 0; a sibling join with a branch no longer than eps_r
    (pu) becomes parent-child), LIFO backtracking over reserved alternatives (1/kappa <= Tpar/Tsib <= kappa), at most
    n_max candidates and `wall` seconds. Decisions on Dr; Dx carried with the same updates. rule: GLOBAL (the arms'
    pair rule; s never a sibling) or LAMBDA (the labelled sensitivity; s may be a sibling, each candidate re-rooted at
    s), see the module docstring.

    Each candidate: dict(edges [(parent, child, dr, dx)] in node ids (s -1, meters 0..n-1, hidden -2, -3, ...),
    log [(kind, a, b, T, reserved)] (sib: a, b siblings; par: a under b; end: the last two nodes joined), parent (the
    candidate it branched from, None for the first), depth (the decision inverted, None for the first)). copy_state:
    snapshots copy the distance matrices (a check of the shared-matrix restore; the library is the same)."""
    if rule not in RULES:
        raise ValueError(f"pair rule {rule!r}: one of {RULES}")
    t0 = perf_counter()
    diagnostics = {} if diagnostics is None else diagnostics
    size = 2*n+1
    A, B = np.zeros((size, size)), np.zeros((size, size))
    A[:n+1, :n+1], B[:n+1, :n+1] = Dr, Dx
    if floor is None:
        floor = FLOOR*max(float(np.median(Dr[0, 1:])), 1e-300)
    short = eps_r+floor
    masks = {}
    stats = dict(reserved=0, sib_to_par=0, clipped=0, decisions=0)
    if rule == LAMBDA:
        stats["s_sibling"] = 0

    def decide(K):
        """(chosen, other or None, mean): decisions as (kind, a, b, T) on matrix indices (par: a under b). GLOBAL: the
        chosen one is the smallest valid decision by the key (T, involves s, PAR before SIB, a, b), errors within the
        floor being ties (Section 5.1). LAMBDA: the pair with the smallest Tsib (= Lambda), ties within the floor by
        (decided parent-child first, a, b); parent-child if its better valid Tpar <= Tsib + floor (FT26 2.5.4's text;
        Algorithm 1 line 6 has a strict <), else siblings. K is kept sorted (a new hidden node has the largest index), so
        the first hit of np.argwhere (row-major) is the smallest (a, b)."""
        m = len(K)
        Ka = np.asarray(K)
        D = A[np.ix_(Ka, Ka)]
        if m not in masks:
            idx = np.arange(m)
            masks[m] = ((idx[None, None, :] == idx[:, None, None]) | (idx[None, None, :] == idx[None, :, None]),
                        np.triu(np.ones((m, m), bool), 1), ~np.eye(m, dtype=bool))
        mask, upper, off = masks[m]
        phi = D[:, None, :]-D[None, :, :]                                          # phi[i, j, k] = D_ik - D_jk
        tsib = np.where(mask, -np.inf, phi).max(2)-np.where(mask, np.inf, phi).min(2)
        mean = (D.sum(1)[:, None]-D.sum(1)[None, :])/(m-2)                          # the masked terms cancel
        tpar = np.abs(D-mean)                                                      # tpar[i, j]: i under j
        is_s, is_meter = Ka == 0, (Ka >= 1) & (Ka <= n)
        par_ok = off & ~is_s[:, None] & ~is_meter[None, :]
        if rule == GLOBAL:
            sib_ok = upper & ~is_s[:, None] & ~is_s[None, :]
            values = {SIB: np.where(sib_ok, tsib, np.inf), PAR: np.where(par_ok, tpar, np.inf)}
            best = min(float(values[SIB].min()), float(values[PAR].min()))
            with_s = is_s[:, None] | is_s[None, :]
            for s_side, kind in ((False, PAR), (False, SIB), (True, PAR), (True, SIB)):
                hit = np.argwhere((values[kind] <= best+floor) & (with_s == s_side))
                if len(hit):
                    break
            i, j = (int(x) for x in hit[0])
        else:
            sib_ok = upper                                                         # s may be a sibling
            lam = np.where(upper, tsib, np.inf)
            tp = np.where(par_ok, tpar, np.inf)
            as_par = np.minimum(tp, tp.T) <= tsib+floor                            # the pair's decided relation
            tied = lam <= float(lam.min())+floor
            hit = np.argwhere(tied & as_par)
            if not len(hit):
                hit = np.argwhere(tied)
            i, j = (int(x) for x in hit[0])
            kind = SIB
            if as_par[i, j]:
                kind = PAR
                ways = [(float(tpar[x, y]), K[x], x, y) for x, y in ((i, j), (j, i)) if par_ok[x, y]]
                i, j = min(ways)[2:]
            values = {SIB: tsib, PAR: tpar}
        T = float(values[kind][i, j])
        other = None
        if kind == SIB:
            ways = [(float(tpar[x, y]), PAR, x, y) for x, y in ((i, j), (j, i)) if par_ok[x, y]]
            if ways:
                other = min(ways, key=lambda c: (c[0], K[c[2]]))
            pair = (other[0] if other else None, T)
        elif sib_ok[min(i, j), max(i, j)]:
            other = (float(tsib[min(i, j), max(i, j)]), SIB, min(i, j), max(i, j))
            pair = (T, other[0])
        else:
            pair = (T, None)
        tp, ts = pair
        if other is None or tp <= floor or ts <= floor or not 1/kappa <= tp/ts <= kappa:
            other = None
        to_index = lambda c: None if c is None else (c[1], K[c[2]], K[c[3]], c[0])
        return to_index((T, kind, i, j)), to_index(other), float(mean[i, j])

    def join(state, decision, reserved):
        """Apply a decision (kind, a, b, T) on matrix indices to state (K, edges, log, nxt) in place."""
        K, edges, log = state["K"], state["edges"], state["log"]
        kind, a, b, T = decision
        if kind == SIB:
            witnesses = [k for k in K if k not in (a, b)]
            mr = float(np.mean(A[a, witnesses]-A[b, witnesses]))
            mx = float(np.mean(B[a, witnesses]-B[b, witnesses]))
            ra = (A[a, b]+mr)/2
            rb = A[a, b]-ra
            if ra <= short or rb <= short:                                          # restriction 3
                near, far = (a, b) if ra <= rb else (b, a)
                if near > n or near == 0:                                          # the near node may be a parent
                    stats["sib_to_par"] += 1                                       # (s is a sibling only in LAMBDA)
                    kind, a, b = PAR, far, near
        if kind == SIB and 0 in (a, b):
            stats["s_sibling"] += 1
        if kind == PAR:
            edges.append((b, a, float(A[a, b]), float(B[a, b])))
            K.remove(a)
        else:
            h = state["nxt"]
            state["nxt"] += 1
            xa = (B[a, b]+mx)/2
            xb = B[a, b]-xa
            rest = [k for k in K if k not in (a, b)]
            new_r = np.array([ra, rb, *((A[a, rest]-ra+A[b, rest]-rb)/2)])
            new_x = np.array([xa, xb, *((B[a, rest]-xa+B[b, rest]-xb)/2)])
            stats["clipped"] += int((new_r < 0).sum()+(new_x < 0).sum())
            new_r, new_x = np.maximum(new_r, 0.), np.maximum(new_x, 0.)          # restriction 2
            to = [a, b, *rest]
            A[h, to] = A[to, h] = new_r
            B[h, to] = B[to, h] = new_x
            A[h, h] = B[h, h] = 0.
            edges += [(h, a, float(new_r[0]), float(new_x[0])), (h, b, float(new_r[1]), float(new_x[1]))]
            K.remove(a)
            K.remove(b)
            K.append(h)
            K.sort()
        log.append((kind, a, b, float(T), reserved))
        stats["decisions"] += 1

    def candidate(state, parent, depth):
        K, edges = state["K"], list(state["edges"])
        s, x = K                                       # s first (index 0) unless a LAMBDA sibling join took it in
        edges.append((s, x, max(float(A[s, x]), 0.), max(float(B[s, x]), 0.)))
        if any(c == 0 for _, c, _, _ in edges):        # s was made a sibling (LAMBDA only): orient the tree from s
            edges = rerooted(edges)
        log = [*state["log"], (END, x, s, float(A[s, x]), False)]
        to = lambda v: node_of(v, n)
        return dict(edges=[(to(p), to(c), dr, dx) for p, c, dr, dx in edges],
                    log=[(kind, to(a), to(b), T, r) for kind, a, b, T, r in log], parent=parent, depth=depth)

    library, stack = [], []
    state = dict(K=list(range(n+1)), edges=[], log=[], nxt=n+1)
    origin = (None, None)
    cap_hit = wall_hit = False
    while True:
        while len(state["K"]) > 2:
            chosen, other, _ = decide(state["K"])
            if other is not None:
                snap = dict(K=list(state["K"]), edges=list(state["edges"]), log=list(state["log"]), nxt=state["nxt"])
                if copy_state:
                    snap["A"], snap["B"] = A.copy(), B.copy()
                stack.append((snap, other, len(library)))
                stats["reserved"] += 1
            join(state, chosen, other is not None)
        library.append(candidate(state, *origin))
        if not stack:
            break
        if len(library) >= n_max:
            cap_hit = True
            break
        if perf_counter()-t0 > wall:
            wall_hit = True
            break
        snap, other, parent = stack.pop()
        if copy_state:
            A[:], B[:] = snap.pop("A"), snap.pop("B")
        state = snap
        origin = (parent, len(state["log"]))
        join(state, other, False)
    diagnostics.update(library_size=len(library), cap_hit=cap_hit, wall_hit=wall_hit, stack_left=len(stack),
                       floor_pu=float(floor), eps_r_pu=float(eps_r), grouping_seconds=perf_counter()-t0, **stats)
    return library


# ------------------------------------------------------------------ Section 6: figures of merit and the selection
def shared_of(edges, n):
    """S(G) = R(G) + j X(G) of a candidate: the summed (dr, dx) edge lengths on the shared part of the paths from s."""
    up = {c: (p, dr, dx) for p, c, dr, dx in edges}
    hidden = sorted({v for e in edges for v in e[:2] if v < -1}, reverse=True)
    col = {**{i: i for i in range(n)}, **{h: n+k for k, h in enumerate(hidden)}}
    anc = np.zeros((n, n+len(hidden)))
    lr, lx = np.zeros(n+len(hidden)), np.zeros(n+len(hidden))
    for v, (p, dr, dx) in up.items():
        lr[col[v]], lx[col[v]] = dr, dx
    for i in range(n):
        v = i
        while v != -1:
            anc[i, col[v]] = 1.
            v = up[v][0]
    return (anc*lr)@anc.T, (anc*lx)@anc.T


def corr(U):
    """Correlation matrix over time of the demeaned columns; a constant column has correlation 0 with the others."""
    Z = U-U.mean(0)
    norm = np.linalg.norm(Z, axis=0)
    ok = norm > 0
    C = np.zeros((U.shape[1], U.shape[1]))
    C[np.ix_(ok, ok)] = (Z[:, ok].T@Z[:, ok])/np.outer(norm[ok], norm[ok])
    np.fill_diagonal(C, 1.)
    return C


def features(cand, data, delta, V0):
    """(F_sen, F_mea, F_pro, F_cor) of one candidate (FT26 eq. 2.49-2.53): the sensitivity fit at S(G); the voltage
    fit of a backward/forward sweep with the measured currents (one sweep is exact with fixed injections) from the
    transformer voltage (flynn_v0: measured V0; flynn: the least-squares level plus the cumulated estimated steps);
    the voltage-order profile; the voltage correlation."""
    U, a, b, dU, da, db, sign_U, corr_U = (data[k] for k in ("U", "a", "b", "dU", "da", "db", "sign", "corr"))
    n = U.shape[1]
    RG, XG = shared_of(cand["edges"], n)
    sen = float(np.linalg.norm(delta[:, None]-dU-da@RG-db@XG))
    drop = a@RG+b@XG
    if V0 is None:
        cum = np.concatenate(([0.], np.cumsum(delta)))
        Vs = float(np.mean(U+drop-cum[:, None]))+cum
    else:
        Vs = V0
    U_hat = np.abs(Vs[:, None]-(a-1j*b)@(RG+1j*XG))
    mea = float(np.linalg.norm(U-U_hat))
    pro = float(np.linalg.norm(sign_U-np.sign(U_hat[:, :, None]-U_hat[:, None, :])))
    cor = float(np.linalg.norm(corr_U-corr(U_hat)))
    return sen, mea, pro, cor


def zscores(F):
    """Each feature as a z-score over the library (0 where it is constant)."""
    F = np.asarray(F, float)
    sd = F.std(0)
    return np.where(sd > 0, (F-F.mean(0))/np.where(sd > 0, sd, 1.), 0.)


def select(F, beta):
    """The selected candidate: argmin of beta . z (FT26 eq. 2.54 on the z-scored features); ties: the earliest. With
    the original beta = (1, 0, 0, 0) this is the smallest F_sen."""
    return int(np.argmin(zscores(F)@np.asarray(beta, float)))


def fit_beta(libraries, ridge=0., iterations=100):
    """Calibrated selection weights (Section 8): libraries = [(F, labels)], F the library's raw features, labels 1 for
    its candidates with the most MAST meters kept. Logistic regression with an intercept on the z-scored features by
    Newton / IRLS (a ridge of 1e-6 when the unpenalised Newton does not converge); beta = minus the feature weights, so
    that select's argmin picks the most probable candidate. Not a QP: numpy only."""
    Z = np.vstack([zscores(F) for F, _ in libraries])
    y = np.concatenate([np.asarray(lab, float) for _, lab in libraries])
    A = np.column_stack((np.ones(len(Z)), Z))
    w = np.zeros(A.shape[1])
    for it in range(iterations):
        p = 1/(1+np.exp(-np.clip(A@w, -500, 500)))
        H = A.T@(A*(p*(1-p))[:, None])+ridge*np.eye(len(w))
        try:
            step = np.linalg.solve(H, A.T@(y-p)-ridge*w)
        except np.linalg.LinAlgError:
            break
        w = w+step
        if not np.all(np.isfinite(w)):
            break
        if np.max(np.abs(step)) < 1e-10:
            return dict(beta=tuple(float(x) for x in -w[1:]), intercept=float(w[0]), ridge=ridge, iterations=it+1,
                        converged=True)
    if ridge == 0.:
        return fit_beta(libraries, 1e-6, iterations)
    return dict(beta=tuple(float(x) for x in -w[1:]), intercept=float(w[0]), ridge=ridge, iterations=iterations,
                converged=False)


# ------------------------------------------------------------------ the arm
def library(P, Q, Y, V0sq, known_v0=False, params=None, diagnostics=None, rule=GLOBAL, fitted=None):
    """Every step of the arm: dict(library, trees, features (candidates x 4), selected, R, X, delta, settings, arm,
    rule). rule: the pair rule (GLOBAL for the arms' rows; LAMBDA only as the labelled sensitivity). fitted: an earlier
    library() result on the same data with the same arm and alpha, whose R, X, delta are reused (no program solved)."""
    diagnostics = {} if diagnostics is None else diagnostics
    p = settings(params, known_v0)
    arm = "flynn_v0" if known_v0 else "flynn"
    if rule not in RULES:
        raise ValueError(f"pair rule {rule!r}: one of {RULES}")
    diagnostics.update(arm=arm, settings={k: v for k, v in p.items()},
                       source="flynn_spec.md (3dc0dc1, amended); F23 rebuilt from FG24 and FT26 (open)")
    if rule != GLOBAL:
        diagnostics["pair_rule"] = f"{rule} (labelled sensitivity, never an arm's row)"
    P, Q, Y, V0sq = (np.asarray(x, float) for x in (P, Q, Y, V0sq))
    U, a, b, V0 = inputs(P, Q, Y, V0sq)
    dU, da, db, dV0 = differences(U, a, b, V0)
    n = U.shape[1]
    if n < 2 or len(dU) < 2:
        raise ValueError("Flynn needs two meters and three hours at least")
    if fitted is None:
        identifiable(da, db, diagnostics)
        R, X, delta = sensitivity(dU, da, db, p["alpha"], dV0 if known_v0 else None, diagnostics)
    else:
        if fitted.get("arm") != arm or fitted["settings"]["alpha"] != p["alpha"]:
            raise ValueError(f"fitted comes from {fitted.get('arm')} with alpha {fitted['settings']['alpha']}, not "
                             f"{arm} with alpha {p['alpha']}")
        R, X, delta = (np.array(fitted[k], float) for k in ("R", "X", "delta"))
        if R.shape != (n, n) or X.shape != (n, n) or delta.shape != (len(dU),):
            raise ValueError("fitted R, X, delta do not match the data's shape")
        diagnostics["program"] = dict(reused=True)
    Dr, Dx = distances(R, X)
    depth = float(np.median(np.diag(R)))
    groups = diagnostics.setdefault("grouping", {})
    lib = grouping(Dr, Dx, n, p["kappa"], p["eps_r"]*depth, p["n_candidates"], p["wall_s"], None, groups, rule=rule)
    t0 = perf_counter()
    data = dict(U=U, a=a, b=b, dU=dU, da=da, db=db, sign=np.sign(U[:, :, None]-U[:, None, :]), corr=corr(U))
    F = np.array([features(c, data, delta, V0 if known_v0 else None) for c in lib])
    chosen = select(F, p["beta"])
    trees = [lines_of(tree_family([e[:3] for e in c["edges"]], n, -np.inf), n) for c in lib]
    under_s = sum(1 for kind, _, b, _, _ in lib[0]["log"] if kind == PAR and b == -1)
    groups.update(distinct_trees=len(set(trees)), median_root_depth=depth, selected=chosen,
                  selected_is_first=chosen == 0, selected_features=dict(zip(FEATURES, map(float, F[chosen]))),
                  first_tree=[list(C) for C in trees[0]], first_par_under_s=under_s,
                  first_decisions=len(lib[0]["log"])-1, feature_seconds=perf_counter()-t0)
    return dict(library=lib, trees=trees, features=F, selected=chosen, R=R, X=X, delta=delta, settings=p, arm=arm,
                rule=rule)


def run(P, Q, Y, V0sq, known_v0=False, params=None, diagnostics=None, keep=None, rule=GLOBAL):
    """The selected candidate's family (builders.tree_family at threshold -inf: every built subtree kept, as for
    Park); keep: a dict that receives library()'s result (diagnosis runners); rule: see library()."""
    out = library(P, Q, Y, V0sq, known_v0, params, diagnostics, rule)
    if keep is not None:
        keep.update(out)
    edges = out["library"][out["selected"]]["edges"]
    return tree_family([e[:3] for e in edges], np.asarray(P).shape[1], -np.inf)


def selfcheck():
    """A noiseless linear feeder (a junction of three children, a junction under a junction, a trunk): flynn_v0
    recovers R, X; flynn the meter distances; both select the true meter groups."""
    n, T = 7, 200
    edges = [(-1, -2, .02), (-2, -3, .03), (-2, 0, .04), (-3, 1, .02), (-3, 2, .03), (-3, -4, .02), (-4, 3, .03),
             (-4, 4, .02), (-2, -5, .025), (-5, 5, .02), (-5, 6, .03)]
    truth = lines_of(tree_family(edges, n, -np.inf), n)
    R = shared_of([(p, c, length, .4*length) for p, c, length in edges], n)[0]
    X = .4*R
    t = np.arange(T)
    rng = np.random.default_rng(20261218)
    P = .004*(1+.3*np.sin(2*np.pi*t/24)[:, None]+.3*rng.uniform(-1, 1, (T, n)))
    Q = .3*P+.001*rng.uniform(-1, 1, (T, n))
    V0 = 1.02+.002*np.sin(2*np.pi*t/24+1)+.001*rng.uniform(-1, 1, T)
    # the exact in-phase model: V0 - U = R a + X b with a = P / U, b = Q / U, solved for U by fixed-point iteration
    U = np.repeat(V0[:, None], n, 1)
    for _ in range(100):
        U = V0[:, None]-(P/U)@R-(Q/U)@X
    Y = V0[:, None]**2-U**2
    out = {}
    for known in (True, False):
        d, keep = {}, {}
        run(P, Q, Y, V0**2, known, None, d, keep)
        Dr = distances(keep["R"], keep["X"])[0]
        Dt = distances(R, X)[0]
        out["flynn_v0" if known else "flynn"] = dict(
            R_error=float(np.abs(keep["R"]-R).max()/R.max()),
            meter_distance_error=float(np.abs(Dr[1:, 1:]-Dt[1:, 1:]).max()/Dt.max()),
            selected=keep["trees"][keep["selected"]] == truth, first=keep["trees"][0] == truth)
    passed = (out["flynn_v0"]["R_error"] < 1e-6 and out["flynn"]["meter_distance_error"] < 1e-6
              and all(v["selected"] and v["first"] for v in out.values()))
    return dict(passed=passed, truth=[list(C) for C in truth], **out)


if __name__ == "__main__":
    result = selfcheck()
    print(result, flush=True)
    raise SystemExit(0 if result["passed"] else 1)
