"""Connection to the frozen node experiment and construction of the new model."""
from dataclasses import dataclass
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import lsq_linear
from scipy.stats import chi2

from prepare import HERE, DEST, CONFIG as CFG, check_vendor
from .domain import Design, Domain

check_vendor()
sys.path.insert(0, str(DEST))
from ptid.cases import physics
from ptid.method import model as original, probe as pricing
from ptid.method.sets import basis, canonical, is_line
from ptid.runs import node_probe, node_probe_roots, node_study as topo

if not Path(topo.__file__).resolve().is_relative_to(DEST):
    raise ImportError("Another ptid checkout is already loaded")
PS = node_probe.PS
ZBASE = topo.BASE_KV ** 2 / topo.BASE_MVA
EFF = 2e-3 / ZBASE  # milliohms -> twice the pu impedance
K = node_probe.FLEX_KW
BASE = topo.BASE_KW
ARCHIVE = json.loads((DEST / "starts.json").read_text(encoding="utf8"))


def to_json(obj):
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(type(obj).__name__)


def vector(n, indices):
    v = np.zeros(n)
    v[list(indices)] = 1.
    return v


@dataclass(frozen=True)
class Inputs:
    history: dict
    laterals: tuple
    group: tuple
    room_up: np.ndarray
    room_down: np.ndarray
    hour: int


@dataclass(frozen=True)
class Case:
    """The simulator and its labels are held outside the design inputs."""
    name: str
    inputs: Inputs
    simulator: object
    legacy_gain: float | None

    def validation_label(self):
        target = topo.truth(self.simulator.f)[2]
        return 0 if target is None else 1 if target == self.inputs.group else -1


def make_case(family, seed, r_mohm):
    # The three small laterals are known by construction. For N6 use the
    # starting proposal, never the final decision or true downstream set.
    if family == "small":
        f = topo.Feeder(blocks=3, per=2, seed=seed, shared=(0, 1) if r_mohm else (),
                        r_shared=r_mohm / 1000., hours=CFG["history_hours"],
                        **node_probe_roots.SETTINGS["base"])
        group = tuple(range(4))
        up = down = vector(f.n, (0, 4)) * K / BASE
        gain = None
    elif family == "n6":
        f = next(node_probe_roots.instances(["base"], [r_mohm / 1000.], [seed]))
        start = ARCHIVE[f"{seed}-{r_mohm}"]
        group, gain = tuple(start["line"]), start["gain"]
        up, down = node_probe.participants(f)
    else:
        raise ValueError(family)
    sim = topo.Simulator(f)
    data = Inputs(sim.history(), tuple(topo.block_meters(f)), group, up, down, CFG["forecast_hour"])
    return Case(f"{family}-{seed}-{r_mohm}", data, sim, gain)


def roles(data):
    """A and C can modulate power. B is in a second candidate child."""
    inside = [m for m in data.laterals if set(m) <= set(data.group)]
    if (len(inside) < 2 or len(inside) == len(data.laterals)
            or tuple(sorted(i for m in inside for i in m)) != data.group):
        raise ValueError("Candidate must combine whole sibling laterals")
    eligible = np.flatnonzero(np.minimum(data.room_up, data.room_down) >= K / BASE)
    a = next((int(i) for i in eligible if i in data.group), None)
    c = next((int(i) for i in eligible if i not in data.group), None)
    b = min(i for m in inside if a not in m for i in m)
    return a, b, c


def coefficients(Z, p, q):
    """Terminal drop per unit coefficient. Z uses one row per branch."""
    return np.hstack((Z.T * (Z @ p), Z.T * (Z @ q)))


def boxfit(A, c, lo, hi):
    fit = lsq_linear(A, c, bounds=(lo, hi), method="bvls", tol=1e-13, max_iter=1000)
    if not fit.success:
        raise ArithmeticError(f"BVLS {fit.status}: {fit.message}")
    x = np.clip(fit.x, lo, hi)
    residual = A @ x - c
    g = A.T @ residual
    # Loss of the feasible fit relative to the global minimum of half RSS.
    gap = float(g @ (x - np.where(g >= 0, lo, hi)))
    if not 0 <= gap <= 1e-6:
        raise ArithmeticError(f"Poor box fit (gap {gap:g})")
    return x, gap


@dataclass(frozen=True)
class Tree:
    family: tuple
    Z: np.ndarray
    A: np.ndarray
    c: np.ndarray
    constant: float
    penalty: float
    lo: np.ndarray
    hi: np.ndarray
    fit: np.ndarray
    fit_gap: float
    check: dict

    def score(self, x):
        r = self.A @ x - self.c
        return float(self.penalty + .5 * (self.constant + r @ r))

    def domain(self, cap):
        radius2 = 2 * (cap - self.penalty) - self.constant
        return Domain(self.lo, self.hi, self.A, self.c, np.sqrt(radius2), self.fit)

    def response(self, u):
        return coefficients(self.Z, u, np.zeros_like(u))


def fit_tree(model, laterals, group=None, floor=4, legacy=False):
    """Stack full time-demeaned GLS rows, then compress them by QR.

    Only the constant last squared residual is removed. Both P and Q
    and the full joint history constraint survive the compression.
    """
    n = model.n
    lines = canonical((*laterals, *((group,) if group is not None else ())))
    family = canonical((*basis(n), *lines))
    k = len(family)
    Z = np.array([vector(n, line) for line in family])
    W = Z - model.gamma * Z.mean(axis=1, keepdims=True)
    D = np.hstack([((flows @ Z.T)[:, None, :] * W.T).reshape(-1, k)
                   for flows in (model.Pt, model.Qt)]) / np.sqrt(model.sigma2)
    y = model.Yt.ravel() / np.sqrt(model.sigma2)
    R = np.linalg.qr(np.column_stack((D, y)), mode="r")
    A, c, constant = R[:-1, :-1], R[:-1, -1], float(R[-1, -1] ** 2)
    G, b = model.gram(family)
    np.testing.assert_allclose(G, A.T @ A, rtol=3e-11, atol=1e-8)
    np.testing.assert_allclose(b, A.T @ c, rtol=3e-11, atol=1e-8)
    np.testing.assert_allclose(model.yy, c @ c + constant, rtol=1e-12)
    lo = np.zeros(2*k)
    hi = EFF * np.repeat([CFG["r_max_mohm"], CFG["x_max_mohm"]], k)
    if group is not None:
        j = family.index(group)
        lo[j] = EFF * floor
        hi[j] = EFF * CFG["segment_r_max_mohm"]
        hi[j+k] = EFF * CFG["segment_x_max_mohm"]
    fit, gap = boxfit(A, c, lo, hi)
    count = sum(is_line(C, n) for C in family)
    penalty = .5 * model.N * model.alpha * count
    wide, wide_gap = boxfit(A, c, np.zeros(2*k), np.full(2*k, original.BOUND))
    check = dict(k=count, old_box_score=.5 * (np.sum((D @ wide - y)**2)) + penalty,
                 old_box_gap=wide_gap, raw_score=.5 * np.sum((D @ fit - y)**2) + penalty,
                 qr_gram_error=np.max(np.abs(G - A.T @ A)))
    if legacy:
        # Optional use of Topo's Gurobi-backed bounded fitter as an audit only.
        score = topo.score(model, lines)
        check["legacy_score"] = score
        check["legacy_delta"] = check["old_box_score"] - score
        if abs(check["legacy_delta"]) > 1e-4:
            raise AssertionError(check)
    tree = Tree(family, Z, A, c, constant, penalty, lo, hi, fit, gap, check)
    if abs(tree.score(fit) - check["raw_score"]) > 1e-7:
        raise AssertionError("Lost history score in QR")
    return tree


@dataclass(frozen=True)
class History:
    inputs: Inputs
    model: object
    trees: tuple[Tree, Tree]
    p: np.ndarray
    q: np.ndarray
    v0sq: float
    beta: float
    floor: float

    def allowance(self, mode):
        if mode == "tight":
            return topo.M
        if mode == "broad":
            return self.beta + .5 * chi2.ppf(CFG["allowance_quantile"], len(self.trees[1].lo))
        raise ValueError(mode)

    def gate(self, mode):
        scores = [t.score(t.fit) for t in self.trees]
        cap = min(scores) + self.allowance(mode)
        if any(s - t.fit_gap > cap + 1e-8 for s, t in zip(scores, self.trees)):
            return cap, None
        if max(scores) >= cap - 1e-9:
            raise ArithmeticError("Unresolved numerical boundary at the history cap")
        return cap, tuple(t.domain(cap) for t in self.trees)


def build(data, floor, legacy=False, model=None):
    h = data.history
    if model is None:
        model, hidden = topo.model_of(h)
        if hidden:
            raise ValueError("These fixed trees assume no unmetered load")
    beta = .5 * model.N * model.alpha
    fc = pricing.forecast(h, h["P"], h["Q"], data.hour)
    # Undo centering for the absolute physical voltage screen.
    p = h["P"].mean(axis=0) + fc["p"]
    q = h["Q"].mean(axis=0) + fc["q"]
    trees = (fit_tree(model, data.laterals, legacy=legacy),
             fit_tree(model, data.laterals, data.group, floor, legacy=legacy))
    return History(data, model, trees, p, q, fc["v0sq"], beta, floor)


def actions(data):
    """Idle, a pure load step on either side, and a balanced transfer."""
    a, _, c = roles(data)
    if a is None or c is None:
        return None
    da, dc = np.eye(len(data.room_up))[[a, c]] * (K / BASE)
    return np.array([0 * da, da, dc, da - dc])


def costs(menu):
    return np.round(BASE * (PS.price_up * np.maximum(menu, 0).sum(1)
                            - PS.price_down * np.minimum(menu, 0).sum(1)), 10)


def covariance(sensors, samples):
    # Linearized meter model: V = 1.02 pu with relative s.d. PS.sigma_v.
    # Independent local errors, one common source, two independent windows.
    variance = 2 * (2 * 1.02**2 * PS.sigma_v)**2 / samples
    n = len(sensors)
    return variance * (np.eye(n) + np.ones((n, n)))


def common_pair(trees, domains):
    """Extend the fitted contracted tree by a line of exactly zero R and X."""
    t0, t1 = trees
    added = next(iter(set(t1.family) - set(t0.family)))
    if t1.lo[t1.family.index(added)] != 0.:
        return None
    x = np.zeros_like(t1.lo)
    for j, group in enumerate(t0.family):
        k = t1.family.index(group)
        x[k] = t0.fit[j]
        x[k + len(t1.family)] = t0.fit[j + len(t0.family)]
    return np.r_[t0.fit, x] if domains[1].violation(x) == 0 else None


def make_design(trees, domains, menu, sensors, budget, samples):
    L = np.linalg.cholesky(covariance(sensors, samples))
    obs = [np.array([t.response(u)[list(sensors)] for u in menu]) for t in trees]
    F = np.linalg.solve(L, np.concatenate((-obs[0], obs[1]), axis=2))
    return Design(domains, F, np.zeros(F.shape[:2]), costs(menu), budget,
                  common_pair(trees, domains))
