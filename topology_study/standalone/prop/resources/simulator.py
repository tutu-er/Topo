"""The simulated feeder: a balanced AC power flow in quarter-hours, read by hourly meters with fixed and random errors.

A case (cases.Case, real_feeders.RealFeeder) supplies n, hours, loads(), voltages() and meters(); the simulator adds what an
order changes and reads the meters. A reading has P, Q (hours x meters), Y = V0^2 - V^2, V0sq and the PCC's Ppcc, Qpcc, in pu."""
from __future__ import annotations

import numpy as np

from .units import BASE_KV, BASE_MVA, SEED

GAIN_KEY = (20261125, 14)       # the stream of the meters' fixed errors


def power_flow(edges, labels, p, q, v0, tolerance=1e-11, max_iterations=300):
    """Backward and forward sweeps on a radial network. edges: [(from, to, r ohm, x ohm)] away from bus 0; labels: the meters'
    buses. Returns (the meters' voltages, the complex power at the PCC), a row for every slot."""
    below, into = {}, {}
    for a, b, r, x in edges:
        below.setdefault(a, []).append(b)
        into[b] = a, r, x
    order = [0]
    for bus in order:
        order.extend(sorted(below.get(bus, ())))
    if len(order) != len(edges)+1 or len(into) != len(edges):
        raise ValueError("the network is not a tree from bus 0")
    at = {bus: k for k, bus in enumerate(order)}
    zbase = BASE_KV**2/BASE_MVA
    load = np.zeros((len(v0), len(order)), complex)
    for k, label in enumerate(labels):
        load[:, at[label]] += p[:, k]+1j*q[:, k]
    parent = {b: at[into[b][0]] for b in order[1:]}
    z = {b: complex(into[b][1], into[b][2])/zbase for b in order[1:]}
    v = np.repeat(np.asarray(v0, float)[:, None], len(order), axis=1).astype(complex)
    for _ in range(max_iterations):
        current = np.conj(load/v)
        for b in reversed(order[1:]):
            current[:, parent[b]] += current[:, at[b]]
        new = v.copy()
        for b in order[1:]:
            new[:, at[b]] = new[:, parent[b]]-z[b]*current[:, at[b]]
        error = np.max(np.abs(new-v))
        v = new
        if np.min(np.abs(v)) < .2:
            raise RuntimeError("collapsed voltage")
        if error < tolerance:
            return np.abs(v)[:, [at[b] for b in labels]], v[:, 0]*np.conj(current[:, 0])
    raise RuntimeError("the power flow did not converge")


class Meters:
    """Each meter's fixed errors (V 0.05%, P and Q 0.3%, the PCC 0.2%) and, for every hour its own stream, the random ones
    (V 0.05%, P and Q 0.5%). gain_key, noise_seed: the case's keys of the two."""

    def __init__(self, n, gain_key, noise_seed, v_noise=5e-4, pq_noise=.005):
        rng = np.random.default_rng(np.random.SeedSequence([*GAIN_KEY, *gain_key]))
        self.n, self.noise_seed, self.v_noise, self.pq_noise = n, noise_seed, v_noise, pq_noise
        self.v_gain, self.v0_gain = .0005*rng.normal(size=n), .0005*rng.normal()
        self.p_gain, self.q_gain = .003*rng.normal(size=n), .003*rng.normal(size=n)
        self.pcc_gain = .002*rng.normal(size=2)

    def read(self, first_hour, p, q, v, v0, s):
        """The readings of the hours from `first_hour` on: p, q, v (hours x meters), v0, s (hours) the true values."""
        out = {k: [] for k in ("P", "Q", "V", "V0", "Ppcc", "Qpcc")}
        for k in range(len(p)):
            rng = np.random.default_rng([SEED, 4, self.noise_seed, self.n, first_hour+k])
            e = lambda shape, sd: sd*rng.normal(size=shape)
            n = self.n
            out["P"].append(p[k]*(1+self.p_gain+e(n, self.pq_noise)))
            out["Q"].append(q[k]*(1+self.q_gain+e(n, self.pq_noise)))
            out["V"].append(v[k]*(1+self.v_gain+e(n, self.v_noise)))
            out["V0"].append(v0[k]*(1+self.v0_gain+e((), self.v_noise)))
            out["Ppcc"].append(s[k].real*(1+self.pcc_gain[0]+e((), self.pq_noise)))
            out["Qpcc"].append(s[k].imag*(1+self.pcc_gain[1]+e((), self.pq_noise)))
        out = {k: np.asarray(a, float) for k, a in out.items()}
        return dict(P=out["P"], Q=out["Q"], Y=out["V0"][:, None]**2-out["V"]**2, V0sq=out["V0"]**2, Ppcc=out["Ppcc"],
                    Qpcc=out["Qpcc"])


def hourly(a):
    """Hourly means of quarter-hours."""
    return a.reshape(len(a)//4, 4, *a.shape[1:]).mean(axis=1)


class Simulator:
    def __init__(self, case):
        self.case = case
        self.p, self.q, self.v0 = case.loads()          # pu, quarter-hours x meters: without any order
        self.meters = case.meters()

    def hours(self, first, count, dp=None, dq=None):
        """The readings of `count` hours from `first` on; dp, dq: the change an order makes (pu, quarter-hours x meters)."""
        rows = slice(4*first, 4*(first+count))
        p, q, v0 = self.p[rows].copy(), self.q[rows].copy(), self.v0[rows]
        if dp is not None:
            p += dp
            q += dq
        v, s = self.case.voltages(p, q, v0)
        return self.meters.read(first, hourly(p), hourly(q), hourly(v), hourly(v0), hourly(s))


def join(a, b):
    """The readings a followed by b."""
    return {k: np.concatenate([a[k], b[k]]) for k in a}
