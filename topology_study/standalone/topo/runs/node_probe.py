"""N4, probing an open node question (experiments/node_miqp/README.md).

After the history (8 days), the node MIQP at the wide junction proposes the best union S*. At every hourly gate
of one extra day the competing trees are the flat junction T, T + S* and T + S' for every union S' that differs from
S* in one child: each such rival is one block's membership question. S* is kept current: one-child moves at every
gate while one scores better, and the node MIQP again every 6 hours. The operator may buy, each hour, one block of
active power at one participating meter (a home battery or an EV charger through an aggregator: 40% of meters, up to
3 kW either way). The block is chosen by eq. (15) of the draft:

    J(u) = psi * sum_k [kappa(m - e_k, q_k(u)) - kappa(m - e_k, q_k(0))] - c(u),

over the rivals k of the leading tree with gap e_k < m (kappa: the expected evidence, counted up to what is still
needed; q_k: the predicted separation, eq. 13), bought only when J > 0. psi = V / m with V = 2000 CNY per resolved
question, the value fixed in the earlier hourly-probing study (2026-11-23). Prices 1.2 CNY/kWh up, 4 CNY/kWh down, at
most 20 CNY per hour and 100 CNY per day; every tree's predicted voltages must stay in [0.96, 1.035] pu.

Arms (paired: same loads, same meter noise in every hour): passive (no block), greedy (eq. 15), random (a random
feasible block in the hours the greedy arm bought). At the end of the day the node MIQP and its flip test run again on
all the data; the decision is right when it names the hidden segment (present, right union) or certifies its absence,
wrong when it names a wrong union or a segment that is not there, and open otherwise.

The tree around the junction is the true one (blocks known): the test isolates the node question.

Run from topology_study:
    python -m topo.runs.node_probe run --workers 8       # experiments/node_miqp/probe.jsonl (resumable)
    python -m topo.runs.node_probe summary
    python -m topo.runs.node_probe run --seeds 21 --r 0.008 --excitation 0.1 --out probe_try.jsonl   # one input
"""
from __future__ import annotations

import numpy as np

from topo.method import probe
from topo.runs.node_study import BASE_KW, M

VALUE = 2000.                       # CNY per resolved question (earlier study's locked value)
PS = probe.ProbeSettings(psi=VALUE/M)
SHARE, FLEX_KW = .4, 3.


def participants(f):
    """Up and down headroom (pu) per meter: a share of the homes with FLEX_KW each; with main_cases.Case.single_flex_kw
    the single connections take part too, with that much (a flexible device: an EV charger or a battery). With
    main_cases.Case.der (microgrid PCC nodes), the microgrids are the participants, each with Case.mg_room()."""
    if getattr(f, "der", ""):
        room = f.mg_room()/BASE_KW
        return room, room.copy()
    rng = np.random.default_rng([20261128, 5, f.n, f.seed])
    room = np.where(rng.random(f.n) < SHARE, FLEX_KW/BASE_KW, 0.)
    if getattr(f, "single_flex_kw", 0.):
        room[f.singles()] = np.maximum(room[f.singles()], f.single_flex_kw/BASE_KW)
    return room, room


def band_ok(preds, u, fc, sigma2):
    """Every tree's predicted V0^2 - V^2 stays inside the voltage band (with z sigma_V of margin) under order u,
    and the PCC stays within the transformer rating."""
    sv = np.sqrt(sigma2)/2
    lo, hi = fc["v0sq"]-(PS.band[1]-PS.z*sv)**2, fc["v0sq"]-(PS.band[0]+PS.z*sv)**2
    if fc["pcc"]+u.sum() > PS.transformer:
        return False
    return all(np.all((t["y"]+t["dy"]@u >= lo) & (t["y"]+t["dy"]@u <= hi)) for t in preds)
