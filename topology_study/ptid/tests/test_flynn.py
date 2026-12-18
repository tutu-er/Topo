"""The Flynn et al. (2023) passive baseline (ptid.runs.flynn; spec experiments/node_miqp/diagnostics/flynn_spec.md) and
the invariance of the passive baselines that existed before it (park, rg, nj, rnj in passive_baselines.run_baseline,
and builders.builder_trees' nine trees): their outputs on fixed inputs are compared with a golden file written at the
code before passive_baselines.py was edited (write_golden below; never rewritten). No case is built here: every input
is drawn from seeded numpy or computed by our own power flow on hand-made feeders.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import warnings
from pathlib import Path

import numpy as np

from ptid.method import builders
from ptid.runs import passive_baselines as pb

GOLDEN = Path(__file__).resolve().parent/"golden"/"passive_baselines_96071c4.json"
GOLDEN_METHODS = ("park", "rg", "nj", "rnj")
GOLDEN_PLATFORM = "win32"        # the golden file was written on this project's Windows PC (sys.platform there)
# Elsewhere (another BLAS / CPU, e.g. the Linux server; P1 review F1) statuses, trees, errors and ints stay exact and
# floats agree within a relative GOLDEN_FLOAT_TOL, or within GOLDEN_FLOAT_ABS absolutely (rounding noise of a value
# that is 0 in exact arithmetic: selfcheck/park's max_abs_cross_meter_pq_corr 1.6e-15 of QR-orthogonal inputs and
# max_raw_resistance_asymmetry 9.1e-13), and a condition number (a key holding "condition") at or above GOLDEN_SINGULAR,
# nonfinite or None on both sides is "singular" on both (fixed_pf/park's pq_condition: 8.0e17 on the PC, 1.4e17 under
# MKL_CBWR=COMPATIBLE on the same PC; Park refuses at 1/eps = 4.5e15 either way). Under MKL_CBWR=COMPATIBLE and
# MKL_ENABLE_INSTRUCTIONS=SSE4_2 on the PC only these keys went beyond a relative 1e-12 (the review's measurement).
GOLDEN_FLOAT_TOL = 1e-9
GOLDEN_FLOAT_ABS = 1e-12
GOLDEN_SINGULAR = 1e12


# ------------------------------------------------------------------ fixed inputs
def random_tree(rng, n, trunk=True, scale=.05):
    """A random rooted tree over meters 0..n-1: every hidden junction has 2 to 4 children, meters are leaves.
    Returns (edges (parent, child, length) with the root -1, meters 0..n-1, hidden -2, -3, ...; the true lines)."""
    edges, lines, nxt = [], [], [-2]

    def build(meters, parent):
        k = int(rng.integers(2, min(4, len(meters))+1))
        cut = np.sort(rng.choice(np.arange(1, len(meters)), k-1, replace=False))
        for group in np.split(np.asarray(meters), cut):
            length = float(scale*rng.uniform(.5, 1.5))
            if len(group) == 1:
                edges.append((parent, int(group[0]), length))
                continue
            h = nxt[0]
            nxt[0] -= 1
            edges.append((parent, h, length))
            lines.append(tuple(sorted(int(i) for i in group)))
            build([int(i) for i in group], h)
    meters = [int(i) for i in rng.permutation(n)]
    if trunk:
        top = nxt[0]
        nxt[0] -= 1
        edges.append((-1, top, float(scale*rng.uniform(.3, 1.))))
        build(meters, top)
    else:
        build(meters, -1)
    return edges, sorted(C for C in lines if 1 < len(C) < n)


def shared_matrix(edges, n):
    """S_ij = the length of the shared part of the root's paths to meters i and j (its diagonal: the depths)."""
    parent = {c: (p, length) for p, c, length in edges}
    paths = []
    for i in range(n):
        path, node = {}, i
        while node != -1:
            p, length = parent[node]
            path[node] = length
            node = p
        paths.append(path)
    S = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            S[i, j] = sum(length for node, length in paths[i].items() if node in paths[j])
    return S


def linear_feeder(seed, n, T, noise):
    """Hourly P, Q (pu), Y = V0^2 - V^2 and V0^2 of a random tree under the linear model V = V0 - R P - X Q, with
    relative noise on the drops; drawn from seeded numpy only."""
    rng = np.random.default_rng(seed)
    edges, lines = random_tree(rng, n)
    R = shared_matrix(edges, n)
    X = .4*R
    t = np.arange(T)
    day = np.sin(2*np.pi*(t/24-.3))
    mean = .004*rng.uniform(.6, 1.4, n)
    P = mean*np.clip(1+.3*day[:, None]+.3*rng.normal(size=(T, n)), .1, 3.)
    Q = .3*P+.05*mean*rng.normal(size=(T, n))
    v0 = 1.02+.002*day+.001*rng.normal(size=T)
    drop = (P@R+Q@X)*(1+noise*rng.normal(size=(T, n)))
    return dict(P=P, Q=Q, Y=v0[:, None]**2-(v0[:, None]-drop)**2, V0sq=v0**2, lines=lines)


def golden_inputs():
    """name -> (P, Q, Y, V0sq): passive_baselines.selfcheck's feeder (its own construction), two noisy linear random
    trees, Park's fixed-power-factor control and a nonpositive squared voltage."""
    n, samples = 5, 192
    truth = {(0, 1), (2, 3, 4), (3, 4)}
    R = np.diag([.12, .09, .10, .11, .12])
    for group, resistance in zip(sorted(truth), (.06, .07, .05)):
        R[np.ix_(group, group)] += resistance
    X = .25*R
    rng = np.random.default_rng(20261128)
    raw = rng.normal(size=(samples, 2*n))
    u, _ = np.linalg.qr(raw-raw.mean(0))
    P = .001+.0001*u[:, :n]
    Q = .0003+.0001*u[:, n:]
    v0 = np.ones(samples)
    drop = P@R+Q@X
    out = dict(selfcheck=(P, Q, v0[:, None]**2-(v0[:, None]-drop)**2, v0**2))
    for name, args in dict(tree10=(20261218, 10, 120, 2e-3), tree14=(20261219, 14, 192, 5e-3)).items():
        d = linear_feeder(*args)
        out[name] = (d["P"], d["Q"], d["Y"], d["V0sq"])
    out["fixed_pf"] = (P, .25*P, out["selfcheck"][2], v0**2)
    Pt, Qt, Yt, Vt = out["tree10"]
    Yt = Yt.copy()
    Yt[3, 2] = 2.
    out["nonpositive"] = (Pt, Qt, Yt, Vt)
    return out


def plain(x):
    """JSON-ready with every float as its repr (exact comparison) and tuples as lists."""
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    if isinstance(x, np.ndarray):
        return plain(x.tolist())
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return "float:"+repr(float(x))
    return x


def golden_outputs():
    """The outputs to compare: run_baseline for park, rg, nj, rnj (status, tree, error, diagnostics; never seconds) on
    every input, and builder_trees' nine trees on the three valid inputs."""
    out = {}
    for name, (P, Q, Y, V0sq) in golden_inputs().items():
        for method in GOLDEN_METHODS:
            r = pb.run_baseline(method, P, Q, Y, V0sq)
            out[f"{name}/{method}"] = plain({k: r.get(k) for k in ("method", "status", "tree", "error", "diagnostics")})
        if name in ("selfcheck", "tree10", "tree14"):
            out[f"{name}/builder_trees"] = plain(builders.builder_trees(P, Q, Y, V0sq))
    return out


def write_golden(commit):
    """Write the golden file once (refuses to overwrite): run at the code before passive_baselines.py was edited."""
    if GOLDEN.exists():
        raise SystemExit(f"{GOLDEN.name} exists: the golden file is never rewritten")
    import hashlib
    files = {p: hashlib.sha256((Path(pb.__file__).resolve().parents[1]/p).read_bytes()).hexdigest()
             for p in ("runs/passive_baselines.py", "method/builders.py")}
    GOLDEN.parent.mkdir(parents=True, exist_ok=True)
    GOLDEN.write_text(json.dumps(dict(written_at=commit, sha256=files, outputs=golden_outputs()), indent=1)+"\n",
                      encoding="utf-8", newline="\n")


def singular(v):
    """A golden-form condition number that says "numerically singular": None (a nonfinite cond), nonfinite, or at or
    above GOLDEN_SINGULAR."""
    if v is None:
        return True
    if not (isinstance(v, str) and v.startswith("float:")):
        return False
    x = float(v[6:])
    return not math.isfinite(x) or x >= GOLDEN_SINGULAR


def float_gap(a, b, key=""):
    """The largest relative difference between two golden-form values (floats as "float:repr"), or None when they
    differ in anything else (keys, lengths, statuses, trees, errors, ints, a nonfinite float). Floats within
    GOLDEN_FLOAT_ABS of each other count 0 (rounding noise around 0), and so do two singular condition numbers (`key`,
    the innermost dict key, holds "condition"; singular())."""
    if isinstance(a, dict) and isinstance(b, dict):
        if sorted(a) != sorted(b):
            return None
        gaps = [float_gap(a[k], b[k], str(k)) for k in a]
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return None
        gaps = [float_gap(x, y, key) for x, y in zip(a, b)]
    elif "condition" in key and singular(a) and singular(b):
        return 0.
    elif isinstance(a, str) and isinstance(b, str) and a.startswith("float:") and b.startswith("float:"):
        x, y = float(a[6:]), float(b[6:])
        if x == y or (math.isnan(x) and math.isnan(y)):
            return 0.
        if not (math.isfinite(x) and math.isfinite(y)):
            return None
        return 0. if abs(x-y) <= GOLDEN_FLOAT_ABS else abs(x-y)/max(abs(x), abs(y))
    else:
        return 0. if a == b else None
    return None if any(g is None for g in gaps) else max(gaps, default=0.)


def test_existing_passive_baselines_bit_identical():
    """park, rg, nj, rnj and the nine builder trees give exactly the golden outputs (status, trees, errors and every
    diagnostic, floats compared by repr), and passive_baselines' own selfcheck still passes. Bit-identity is asserted
    on the platform the golden file was written on; elsewhere (another BLAS / CPU) statuses, trees, errors and ints
    stay exact and floats must agree to GOLDEN_FLOAT_TOL (float_gap: rounding noise around 0 and singular condition
    numbers aside), the largest difference reported as a warning."""
    golden = json.loads(GOLDEN.read_text(encoding="utf-8"))["outputs"]
    now = golden_outputs()
    assert sorted(now) == sorted(golden)
    if sys.platform == GOLDEN_PLATFORM:
        for key in golden:
            assert now[key] == golden[key], key
    else:
        worst = 0.
        for key in golden:
            gap = float_gap(now[key], golden[key])
            assert gap is not None and gap <= GOLDEN_FLOAT_TOL, (key, gap)
            worst = max(worst, gap)
        if worst:
            warnings.warn(f"golden floats differ by up to {worst:.1e} relative on {sys.platform} (written on "
                          f"{GOLDEN_PLATFORM}); statuses, trees and errors are identical")
    assert pb.selfcheck()["passed"]


def test_golden_float_gap():
    """The comparison used off the golden platform: floats within a relative gap, everything else exact; rounding
    noise around 0 (GOLDEN_FLOAT_ABS) and two singular condition numbers count 0, nothing else does."""
    a = {"status": "ok", "tree": [[0, 1]], "d": {"x": "float:1000.0", "y": [3, "float:nan"]}}
    b = {"status": "ok", "tree": [[0, 1]], "d": {"x": "float:1000.0000000001", "y": [3, "float:nan"]}}
    assert 0 < float_gap(a, b) < 1e-12 and float_gap(a, a) == 0.
    for change in (dict(tree=[[0, 2]]), dict(status="failed"), dict(d={"x": "float:1000.0", "y": [4, "float:nan"]}),
                   dict(d={"x": "float:inf", "y": [3, "float:nan"]})):
        assert float_gap(a, {**b, **change}) is None, change
    assert float_gap(a, {**b, "d": {"x": "float:1000.001", "y": [3, "float:nan"]}}) > GOLDEN_FLOAT_TOL
    noise = {"max_abs_cross_meter_pq_corr": "float:1.5608966609676641e-15", "r": "float:9.076252195935172e-13"}
    assert float_gap(noise, {"max_abs_cross_meter_pq_corr": "float:1.592e-15", "r": "float:9.0765e-13"}) == 0.
    assert float_gap(noise, {**noise, "r": "float:3e-12"}) > GOLDEN_FLOAT_TOL               # beyond the floor
    cond = {"pq_condition": ["float:8.004972391762501e+17"], "max_pq_condition": "float:96.9"}
    for other in ("float:1.41e+17", "float:inf", None):
        assert float_gap(cond, {**cond, "pq_condition": [other]}) == 0., other
    for other in ("float:1e+11", "float:96.9"):                                             # one side regular
        assert float_gap(cond, {**cond, "pq_condition": [other]}) > GOLDEN_FLOAT_TOL, other
    assert float_gap(cond, {**cond, "max_pq_condition": "float:97.0"}) > GOLDEN_FLOAT_TOL     # only singular ones
    assert float_gap({"x": "float:1e+17"}, {"x": "float:2e+17"}) > GOLDEN_FLOAT_TOL         # only "condition" keys


# ------------------------------------------------------------------ Flynn: our own AC power flow, noiseless
AC_TRUTH = {"wide": [(0, 1, 2, 3), (2, 3), (5, 6, 7)], "binary": [(0, 1, 2), (1, 2), (3, 4, 5), (4, 5)]}
AC_CABLES = {        # (from bus, to bus, r ohm), x = 0.4 r; bus 0 = the LV board s, 1-4 latent junctions, 10.. meters
    "wide": [(0, 1, .040), (1, 10, .060), (1, 11, .050), (1, 2, .030), (2, 12, .050), (2, 13, .070), (0, 14, .080),
             (0, 3, .035), (3, 15, .050), (3, 16, .060), (3, 17, .045)],
    "binary": [(0, 1, .040), (1, 10, .060), (1, 2, .030), (2, 11, .050), (2, 12, .070), (0, 3, .035), (3, 13, .050),
               (3, 4, .025), (4, 14, .060), (4, 15, .045)]}


def ac_feeder(days=8, seed=20261218, v0_steps=True, layout="wide"):
    """A noiseless feeder through physics.power_flow (0.4 kV, 0.2 MVA base, as node_study.network). "wide" (8 meters):
    the LV board s feeds a latent junction J1 with three children (meters 0 and 1 and a latent junction J2 with two
    children, meters 2 and 3), a meter on its own service cable (4) and a latent junction J3 with three children
    (meters 5, 6, 7); no trunk (s itself has three children). "binary" (6 meters): every latent junction has two
    children (J1: meter 0 and J2 = {1, 2}; J3: meter 3 and J4 = {4, 5}), s two. Quarter-hour loads (power factor
    0.90-0.99, drawn per meter and slot), a PCC voltage with a daily term and steps; readings without meter errors,
    hourly means (physics.hourly), as run_baseline receives them. Returns P, Q, Y, V0sq (T x n, T = 24 days)."""
    from ptid.cases import physics
    rng = np.random.default_rng(seed)
    slots = 96*days
    cables = AC_CABLES[layout]
    meters = sorted(b for _, b, _ in cables if b >= 10)
    junctions = sorted({a for a, _, _ in cables} | {b for _, b, _ in cables if b < 10})
    network = dict(root_bus=0, buses=[dict(bus_id=b) for b in (*junctions, *meters)], base_kv=.4, base_mva=.2,
                   branches=[dict(from_bus=a, to_bus=b, r_ohm=r, x_ohm=.4*r, status=True) for a, b, r in cables])
    t = np.arange(slots)
    daily = np.sin(2*np.pi*(t/96-.3))
    hourly_load = rng.normal(size=(slots//4, len(meters))).repeat(4, axis=0)
    p = .02*rng.uniform(.5, 1.5, len(meters))*np.clip(1+.4*daily[:, None]+.4*hourly_load
                                                       + .1*rng.normal(size=(slots, len(meters))), .1, None)
    q = p*np.tan(np.arccos(rng.uniform(.90, .99, p.shape)))
    v0 = 1.02+.003*daily+(.002*rng.normal(size=slots//4).repeat(4) if v0_steps else 0.)
    order, v, supply, _ = physics.power_flow(network, meters, p, q, v0)
    V = physics.hourly(v[:, [order.index(b) for b in meters]])
    P, Q, V0 = physics.hourly(p), physics.hourly(q), physics.hourly(v0)
    return P, Q, V0[:, None]**2-V**2, V0**2


def junction_splits(layout):
    """The lines a split of a junction with three or more children can add: for every such node of the layout (s
    included), the union of the meter sets of exactly two of its children."""
    cables = AC_CABLES[layout]
    meters = sorted(b for _, b, _ in cables if b >= 10)
    children = {}
    for a, b, _ in cables:
        children.setdefault(a, []).append(b)
    below = lambda v: [meters.index(v)] if v >= 10 else [i for c in children[v] for i in below(c)]
    return {tuple(sorted(below(x)+below(y))) for kids in children.values() if len(kids) >= 3
            for x, y in itertools.combinations(kids, 2)}


def no_seconds(x):
    """Diagnostics without the wall-clock fields (every key ending in "seconds")."""
    if isinstance(x, dict):
        return {k: no_seconds(v) for k, v in x.items() if not str(k).endswith("seconds")}
    if isinstance(x, (list, tuple)):
        return [no_seconds(v) for v in x]
    return x


def check_candidate(cand, n):
    """A valid radial candidate: meters only as leaves, s (-1) never a child, one parent per node, edges = nodes - 1,
    every meter reached (tree_family raises otherwise), a laminar family."""
    from ptid.method.sets import laminar
    parents = {}
    for p, c, dr, dx in cand["edges"]:
        assert c != -1 and not 0 <= p < n and c not in parents and dr >= 0 and dx >= 0, (p, c)
        parents[c] = p
    nodes = {v for e in cand["edges"] for v in e[:2]}
    assert len(cand["edges"]) == len(nodes)-1 and set(range(n)) <= nodes
    family = builders.tree_family([e[:3] for e in cand["edges"]], n, -np.inf)
    assert laminar(family)


def test_flynn_original_parameters():
    """The original rows' parameters (spec Section 8): kappa 10 (F23's published value), alpha 0.01 and cap 500
    (Fang's values when he ran F23), eps_r 0 (unpublished: our choice, not a published default), wall guard 600 s and
    beta (1, 0, 0, 0) (ours); flynn_v0 has no alpha; run_baseline records them; tuning parameters only for the Flynn
    arms, anything malformed refused with ValueError before any data are read."""
    from ptid.runs import flynn
    assert flynn.DEFAULTS == dict(alpha=.01, eps_r=0., beta=(1., 0., 0., 0.), kappa=10., n_candidates=500, wall_s=600.)
    assert flynn.settings() == flynn.DEFAULTS
    assert flynn.settings(None, True) == {**flynn.DEFAULTS, "alpha": None}
    assert flynn.TUNABLE == ("eps_r", "alpha", "beta")
    P, Q, Y, V0sq = ac_feeder(days=2)
    for method in ("flynn", "flynn_v0"):
        r = pb.run_baseline(method, P, Q, Y, V0sq)
        assert r["status"] == "ok" and r["diagnostics"]["settings"] == flynn.settings(None, method == "flynn_v0")
    tuned = pb.run_baseline("flynn", P, Q, Y, V0sq, params=dict(eps_r=.02, alpha=.1))
    assert tuned["status"] == "ok" and tuned["diagnostics"]["settings"]["alpha"] == .1
    assert tuned["diagnostics"]["grouping"]["eps_r_pu"] == .02*tuned["diagnostics"]["grouping"]["median_root_depth"]
    for method, params in (("rg", {}), ("park", dict(eps_r=0.)), ("flynn_v0", dict(alpha=.01)),
                           ("flynn", dict(kappa=5.)), ("flynn", dict(alpha=0.)), ("flynn", dict(beta=(1., 0.))),
                           ("flynn", dict(beta=1.)), ("flynn", dict(eps_r="x")), ("flynn", dict(alpha=None)),
                           ("flynn", [("eps_r", 0.)])):
        try:
            pb.run_baseline(method, P, Q, Y, V0sq, params=params)
        except ValueError:
            continue
        raise AssertionError(f"{method} accepted {params}")


def test_flynn_linear_exact():
    """The exact in-phase model on a hand tree (a junction of three children, a junction under a junction, a trunk):
    flynn_v0 recovers R and X, flynn the meter-to-meter distances (R up to the common offset), and both the true meter
    groups, first and selected (flynn.selfcheck)."""
    from ptid.runs import flynn
    out = flynn.selfcheck()
    assert out["passed"], out
    assert out["flynn_v0"]["R_error"] < 1e-6 and out["flynn"]["meter_distance_error"] < 1e-6


def test_flynn_ac_noiseless_recovers_the_tree():
    """Our own AC power flow, no meter errors, hourly means (FT26 Table 2.2 lists exact noiseless recovery for F23).
    Every program solved to optimality, its objective equal to the recomputed residuals (fit_check).
    - "binary" (latent junctions of two children), the original parameters: both arms return the true meter groups,
      first and selected.
    - "wide" (latent junctions of three children, s with three), eps_r = 0.01 of the median root depth (a value of the
      calibration grid; F23's restriction 3): both arms exact, first and selected. At the original eps_r = 0 (our
      choice: the value is unpublished) every true line is found and each extra line is a split of a three-child
      junction (the union of exactly two of its children, junction_splits): with one witness left (|K| = 3) Tsib is
      0, and the linearisation error (about 1e-4 of the distances, far above the floor) gives the third child's
      branch a length just above 0; restriction 3 with eps_r > 0 is what the method has against it."""
    splits = junction_splits("wide")
    assert splits == {(0, 1), (0, 2, 3), (1, 2, 3), (5, 6), (5, 7), (6, 7), (0, 1, 2, 3, 4), (0, 1, 2, 3, 5, 6, 7),
                      (4, 5, 6, 7)}
    for layout, params in (("binary", None), ("wide", dict(eps_r=.01)), ("wide", None)):
        truth = set(AC_TRUTH[layout])
        P, Q, Y, V0sq = ac_feeder(layout=layout)
        for method in ("flynn", "flynn_v0"):
            r = pb.run_baseline(method, P, Q, Y, V0sq, params=params)
            assert r["status"] == "ok", r
            prog, groups = r["diagnostics"]["program"], r["diagnostics"]["grouping"]
            assert prog["status_name"] == "OPTIMAL" and prog["fit_check"] < 1e-5, prog
            assert prog["min_C3_over_median_depth"] > -1e-6
            assert not groups["cap_hit"] and not groups["wall_hit"]
            if layout == "wide" and params is None:
                extra = set(r["tree"])-truth
                assert truth <= set(r["tree"]), (method, r["tree"])
                assert extra <= splits, (method, extra)
                continue
            assert set(r["tree"]) == truth, (layout, method, r["tree"])
            assert set(map(tuple, groups["first_tree"])) == truth


def test_flynn_grouping_exact_metrics():
    """Exact tree metrics of 50 random trees (5-30 meters, latent junctions of 2-4 children, with and without a
    trunk): the first candidate is the true tree; every candidate is valid; the library stays within the cap."""
    from ptid.method.sets import lines_of
    from ptid.runs import flynn
    for seed in range(50):
        rng = np.random.default_rng(7000+seed)
        n = int(rng.integers(5, 31))
        edges, truth = random_tree(rng, n, trunk=bool(seed % 2))
        S = shared_matrix(edges, n)
        Dr, Dx = flynn.distances(S, .4*S)
        lib = flynn.grouping(Dr, Dx, n, diagnostics={})
        assert 1 <= len(lib) <= flynn.N_CANDIDATES
        first = lines_of(builders.tree_family([e[:3] for e in lib[0]["edges"]], n, -np.inf), n)
        assert sorted(first) == sorted(truth), seed
        for cand in lib:
            check_candidate(cand, n)


def test_flynn_lambda_rule_sensitivity():
    """The labelled sensitivity rule (FT26 2.5.4's wording: the pair with the smallest Lambda = Tsib, then parent-child
    if Tpar <= Tsib; s may be a sibling, the tree re-rooted at s): exact on the exact metrics of the same 50 random
    trees (using s-sibling joins), every candidate valid and rooted at s on noisy metrics, the shared-matrix restore
    equal to full copies; the arms' GLOBAL rule never makes s a sibling. Unknown rules are refused."""
    from ptid.method.sets import lines_of
    from ptid.runs import flynn
    s_siblings = 0
    for seed in range(50):
        rng = np.random.default_rng(7000+seed)
        n = int(rng.integers(5, 31))
        edges, truth = random_tree(rng, n, trunk=bool(seed % 2))
        S = shared_matrix(edges, n)
        Dr, Dx = flynn.distances(S, .4*S)
        diag = {}
        lib = flynn.grouping(Dr, Dx, n, diagnostics=diag, rule=flynn.LAMBDA)
        first = lines_of(builders.tree_family([e[:3] for e in lib[0]["edges"]], n, -np.inf), n)
        assert sorted(first) == sorted(truth), seed
        s_siblings += diag["s_sibling"]
        for cand in lib:
            check_candidate(cand, n)
    assert s_siblings > 0
    for seed in range(12):
        rng = np.random.default_rng(9100+seed)
        n = int(rng.integers(8, 18))
        edges, _ = random_tree(rng, n, trunk=bool(seed % 2))
        S = shared_matrix(edges, n)
        E = .02*S.mean()*rng.normal(size=(n, n))
        S = S+(E+E.T)/2
        Dr, Dx = flynn.distances(S, .4*S)
        diag = {}
        lib = flynn.grouping(Dr, Dx, n, n_max=40, diagnostics=diag, rule=flynn.LAMBDA)
        same = flynn.grouping(Dr, Dx, n, n_max=40, diagnostics={}, copy_state=True, rule=flynn.LAMBDA)
        assert [c["edges"] for c in same] == [c["edges"] for c in lib]
        for cand in lib:
            check_candidate(cand, n)
        glob = {}
        lib = flynn.grouping(Dr, Dx, n, n_max=40, diagnostics=glob)
        assert "s_sibling" not in glob
        assert not any(kind == flynn.SIB and -1 in (a, b) for c in lib for kind, a, b, _, _ in c["log"])
    try:
        flynn.grouping(Dr, Dx, n, diagnostics={}, rule="smallest")
    except ValueError:
        pass
    else:
        raise AssertionError("an unknown pair rule was accepted")


def test_flynn_fitted_reuse():
    """library(..., fitted=earlier result) skips the program and gives the library a fresh run gives (the same arm,
    alpha and data; other eps_r, beta or pair rule allowed); a fit of another arm or alpha is refused."""
    from ptid.runs import flynn
    P, Q, Y, V0sq = ac_feeder(days=3, seed=5)
    for known in (True, False):
        out = flynn.library(P, Q, Y, V0sq, known, None, {})
        for params, rule in ((None, flynn.GLOBAL), (dict(eps_r=.02), flynn.GLOBAL), (None, flynn.LAMBDA)):
            d = {}
            again = flynn.library(P, Q, Y, V0sq, known, params, d, rule, fitted=out)
            fresh = flynn.library(P, Q, Y, V0sq, known, params, {}, rule)
            assert d["program"] == dict(reused=True)
            assert [c["edges"] for c in again["library"]] == [c["edges"] for c in fresh["library"]]
            assert again["features"].tolist() == fresh["features"].tolist() and again["selected"] == fresh["selected"]
        refused = [(not known, None)] if known else [(True, None), (False, dict(alpha=.1))]
        for other, params in refused:
            try:
                flynn.library(P, Q, Y, V0sq, other, params, {}, fitted=out)
            except ValueError:
                continue
            raise AssertionError(f"a fit of {out['arm']} was reused for known_v0={other}, params={params}")


def test_flynn_backtracking_last_in_first_out():
    """On noisy tree metrics (several ambiguous decisions): candidate c > 0 inverts the most recently reserved,
    not yet used alternative (a stack replayed from the decision logs); it shares its parent's decisions before the
    inverted one, which the parent had reserved, and joins the same pair; every candidate is valid; the cap holds."""
    from ptid.runs import flynn
    seen = 0
    for seed in range(12):
        rng = np.random.default_rng(9100+seed)
        n = int(rng.integers(8, 18))
        edges, _ = random_tree(rng, n, trunk=bool(seed % 2))
        S = shared_matrix(edges, n)
        E = .02*S.mean()*rng.normal(size=(n, n))
        S = S+(E+E.T)/2
        Dr, Dx = flynn.distances(S, .4*S)
        diag = {}
        lib = flynn.grouping(Dr, Dx, n, n_max=40, diagnostics=diag)
        assert len(lib) <= 40 and diag["library_size"] == len(lib)
        same = flynn.grouping(Dr, Dx, n, n_max=40, diagnostics={}, copy_state=True)
        assert [c["edges"] for c in same] == [c["edges"] for c in lib]      # shared-matrix restore = full copies
        stack = []
        for c, cand in enumerate(lib):
            check_candidate(cand, n)
            start = -1
            if c:
                assert stack.pop() == (cand["parent"], cand["depth"])
                parent, depth = lib[cand["parent"]], cand["depth"]
                assert cand["log"][:depth] == parent["log"][:depth]
                assert parent["log"][depth][4] and not cand["log"][depth][4]
                assert {parent["log"][depth][1], parent["log"][depth][2]} == {cand["log"][depth][1],
                                                                              cand["log"][depth][2]}
                start = depth
            stack += [(c, i) for i, entry in enumerate(cand["log"]) if i > start and entry[4]]
        assert len(stack) == diag["stack_left"]
        assert diag["cap_hit"] == (len(lib) == 40 and bool(stack))
        seen += len(lib) > 2
    assert seen >= 6


def test_flynn_failed_cases_are_reported_not_raised(monkeypatch):
    """Nonpositive squared voltage, constant data (P, Q, Y and V0sq), one power factor at every meter (no R_ij fixed:
    the guard), a nonfinite reading, a single meter and a program that stops at its barrier iteration limit (the real
    status check, not a stub) all give status "failed" with the reason, never an exception. Collinear meters that leave
    R fixed go on and are listed: one meter at a fixed power factor; two at the same one (their R_ij unfixed, listed);
    a different fixed power factor at every meter (R_ij fixed by symmetry); no reactive power anywhere (R fixed)."""
    from ptid.runs import flynn
    P, Q, Y, V0sq = ac_feeder(days=2)
    bad_v = Y.copy()
    bad_v[5, 3] = V0sq[5]+1.
    nan = P.copy()
    nan[0, 0] = np.nan
    constant = (np.full_like(P, .01), np.full_like(Q, .003), np.full_like(Y, float(Y.mean())),
                np.full_like(V0sq, float(V0sq.mean())))
    cases = dict(nonpositive=(P, Q, bad_v, V0sq), constant=constant, fixed_pf=(P, .3*P, Y, V0sq),
                 nonfinite=(nan, Q, Y, V0sq), one_meter=(P[:, :1], Q[:, :1], Y[:, :1], V0sq))
    for name, args in cases.items():
        for method in ("flynn", "flynn_v0"):
            r = pb.run_baseline(method, *args)
            assert r["status"] == "failed" and r["tree"] is None and r["error"], (name, method, r)
            if name in ("constant", "fixed_pf"):
                assert r["error"].startswith(flynn.GUARD), r["error"]

    n = P.shape[1]
    one, two = Q.copy(), Q.copy()
    one[:, 4] = .3*P[:, 4]
    two[:, [3, 4]] = .3*P[:, [3, 4]]
    ratios = np.linspace(.2, .45, n)
    go_on = dict(one=(one, [4], {4: "ratio"}, []), two=(two, [3, 4], {3: "ratio", 4: "ratio"}, [[3, 4]]),
                 every=(ratios*P, list(range(n)), {j: "ratio" for j in range(n)}, []),
                 no_q=(0.*P, list(range(n)), {j: "no_q" for j in range(n)}, []))
    for name, (q, meters, kinds, pairs) in go_on.items():
        for method in ("flynn", "flynn_v0"):
            r = pb.run_baseline(method, P, q, Y, V0sq)
            d = r["diagnostics"]
            assert r["status"] == "ok", (name, method, r)
            assert d["collinear_meters"] == meters and d["collinear_kinds"] == kinds, (name, method, d)
            assert d["unidentified_pairs"] == pairs, (name, method, d)

    monkeypatch.setitem(flynn.BARRIER, "BarIterLimit", 1)
    for method in ("flynn", "flynn_v0"):
        r = pb.run_baseline(method, P, Q, Y, V0sq)
        assert r["status"] == "failed" and "ITERATION_LIMIT" in r["error"], r
        assert r["diagnostics"]["program"]["status_name"] == "ITERATION_LIMIT"
        assert r["diagnostics"]["program"]["retried_numeric"] is False


def test_flynn_deterministic():
    """Two runs on the same data give the same tree, library and diagnostics (wall-clock fields aside)."""
    from ptid.runs import flynn
    P, Q, Y, V0sq = ac_feeder(days=3, seed=5)
    for known in (False, True):
        runs = []
        for _ in range(2):
            d, keep = {}, {}
            family = flynn.run(P, Q, Y, V0sq, known, None, d, keep)
            runs.append((family, no_seconds(d), [c["edges"] for c in keep["library"]], keep["features"].tolist()))
        assert runs[0] == runs[1]


def test_flynn_selection_rules():
    """The original selection is the smallest F_sen (earliest on ties); fit_beta's weights pick the labelled
    candidates when one feature separates them."""
    from ptid.runs import flynn
    F = np.array([[3., 1., 0., 0.], [1., 5., 0., 0.], [1., 0., 0., 0.], [2., 9., 0., 0.]])
    assert flynn.select(F, flynn.BETA) == 1
    rng = np.random.default_rng(3)
    libraries = []
    for _ in range(20):
        F = rng.normal(size=(12, 4))
        labels = (F[:, 2] < np.sort(F[:, 2])[2]).astype(float)                 # the two smallest F_pro
        F[:, 2] += .3*rng.normal(size=12)
        libraries.append((F, labels))
    fit = flynn.fit_beta(libraries)
    assert np.argmax(np.abs(fit["beta"])) == 2 and fit["beta"][2] > 0


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--write-golden", metavar="COMMIT", required=True)
    write_golden(parser.parse_args().write_golden)
    print("written", GOLDEN.name)
