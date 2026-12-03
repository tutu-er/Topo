"""N11 (development): the shared main case set, one set of feeders for the paper's three results.

Purpose (the user's design, 2026-11-29): one set of feeders that shows (1) the accuracy of the identification, (2) that
the node MIQP is needed, and (3) what probing adds, instead of a different case set per result. It keeps what the
successful cases (N5, N7, N8) showed, short root lines and many parallel children at one junction, and makes the
children differ: single homes, laterals of 3 to 4 homes, and laterals with a sub-lateral.

Layout (a street cabinet near the transformer):
  PCC (bus 0) -- trunk 0.016 ohm -- cabinet (bus 1). The cabinet has `width` children, directly or behind root lines.
  Child kinds, drawn per child from the seed:
    home      (1,)     a home on its own service cable (0.015-0.025 ohm) at the parent bus             (15%)
    lateral   (k,)     a lateral cable (0.03-0.05 ohm) to a bus with k = 3-4 homes on service cables    (55%)
    split     (3, b)   a lateral cable to a bus with b = 1-2 homes on service cables and a sub-lateral  (30%)
                       (0.035-0.05 ohm) to a bus with 3 homes
  Root lines: short cables (r = 0.0025 or 0.0035 ohm, about 20 to 30 m of 240 mm2 cable; x = 0.4 r) from the cabinet
  to a bus that feeds a share of the children:
    one     one root line feeding 70% of the children;
    chain   a root line feeding 80%, and inside it a second one feeding 50% (nested lines near the root);
    control no root line (every child at the cabinet).
  For one seed and width the five feeders share the children, the cable draws, the loads and the meter errors; only
  the root lines differ.
  Truth: every group of two or more meters behind one cable: laterals (2 or more homes), sub-laterals (2 or more
  homes) and root lines. Single homes and the homes hanging at a lateral's bus are leaves.
Loads, AC power flow, hourly readings and meter errors are node_study's (the same as every N test).

Design steps on development seeds 81-82 (true evidence and builder trees only, no method run):
  1. First draw (sub-laterals of 2-3 homes on 0.02-0.035 ohm, laterals of 2-4 homes, inner chain line 45%): several
     sub-laterals had true evidence below 0 (a line no method can see), the 14-meter inner chain line about 0.
     Changed to sub-laterals of 3 homes on 0.035-0.05 ohm (the laterals' cable class), laterals of 3-4 homes, inner
     line 50%: every lateral and sub-lateral then has true evidence 7 or more (34 of 34 on seed 81, 31 of 31 on 82).
  2. Root-line r scanned from 0.002 to 0.004 ohm: the nine builders' trees almost never hold a root line (the best
     builder's tree, volt_m, 0 of 12 on seed 81; the pool at most 4 of 9 builders), at every r; true evidence 5 to
     230. r = 0.0025 and 0.0035 were chosen to cover both hard lines (evidence 5 to 15, where probing has room) and
     clear ones.
  3. Node refinement from the true children (`check`, rows main_design.jsonl and main_design_warm.jsonl): with a
     30 s limit the node MIQP missed root lines at 16 and 20 children (it stopped at the limit with a poor union;
     at 120 s it proved the optimum). With 60 s it found every root line at 16 children of the base mix; at 20
     children only the node MIQP started from a greedy incumbent found them (5 of 6 against 0). So the proposed
     arm uses that warm start (identify.Settings.node_warm) and the 'mid' limits (60 s per tree and node solve).
     Mixes with many single homes ('dense', 'street') were dropped: there the best union often differs from the
     root line by one single home, a data limit no passive search removes.
  4. Baselines (the user's choice, 2026-11-29): the nine tree builders (NJ, RNJ, RG, ...) and the basic method
     (Algorithm 1 without the node MIQP). A greedy union search at wide nodes (identify.Settings.wide_node_greedy,
     arm L) stays available as an ablation and is not a case-study baseline.
  Final development design: base mix, 12, 16 and 20 children, r = 0.0025 and 0.0035 ohm, excitation 0.32.

Run from topology_study:
    python -m topo.runs.main_cases show --seeds 81            # the feeders and the true evidence of every line
    python -m topo.runs.main_cases run --seeds 81 --limits mid --out experiments/node_miqp/main_mid_dev.jsonl
                                                              # basic (B) and proposed (D), end to end
    python -m topo.runs.main_cases summary
    python -m topo.runs.main_cases probe --seeds 81 --workers 6   # N10's equal-data probing on the proposed trees
    python -m topo.runs.main_cases ladder                         # basic, proposed, proposed with probing
E8, the hidden source (twins of A1 and A2p with one unmetered load):
    python -m topo.runs.main_cases hidden-check --layouts A1 --per-seed 1 --out experiments/node_miqp/hidden_check_dev.jsonl
    python -m topo.runs.main_cases run --hidden --seeds 81 --per-seed 2 --limits mid --pool dev \\
        --out experiments/node_miqp/hidden_dev.jsonl              # B, D (PCC used) and B0, D0 (PCC ignored)
    python -m topo.runs.main_cases hidden-summary --out experiments/node_miqp/hidden_dev.jsonl
"""
from __future__ import annotations
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import zlib

import numpy as np

from topo.method.sets import canonical
from topo.runs.node_study import BASE_KV, BASE_KW, BASE_MVA, SEED, TRUNK

LOAD_SCALE = 3.                      # real (EDP) home profiles times 3: houses, mean about 0.7 kW
TAN_PF = float(np.tan(np.arccos(.95)))  # the dataset's power factor
FUSE_KW = 14.5                        # a house's main fuse (63 A at 230 V): no hourly load above it
# The M layouts (the user, 2026-11-30): each meter is the PCC of a microgrid, whose inside is its owner's business; the
# DSO identifies its own network between the PCCs. "Most of the nodes are under DERs/microgrids": 70% of the nodes are
# microgrids (rooftop PV and a battery under the microgrid's controller, on self-consumption or a time-of-use
# schedule); the rest plain homes. A microgrid's controller can run its battery at full power for an hour's order
# (a 2-hour battery can, from half charge); plain homes take no orders. PV within the 200 kVA transformer: about
# 0.7 x 3 kWp per node. Seed-81 design check (diagnostics/mg_design_s81.jsonl): with half the battery power a day
# gave the open questions 1.6-2.5 against shortfalls of 3.4-3.9, the same as a 2.3 kW device.
DERS = {"mg": dict(share=.8, kwp=(2., 4.), bat_kw=(5., 10.), hours=2., tou=.4, room=1.),
        "mg_tou": dict(share=.8, kwp=(2., 4.), bat_kw=(5., 10.), hours=2., tou=.8, room=1.),
        # today's high-DER LV (the user, 2026-11-30: "is the situation reasonable?"): 60% microgrids, 3-6 kW home
        # batteries (0.65-1.06 times the transformer in all, against 1.6-2.4 for "mg"), and the battery never makes
        # its PCC import more than the house's main fuse (FUSE_KW, as the A cases' homes)
        "mg_today": dict(share=.6, kwp=(2., 4.), bat_kw=(3., 6.), hours=2., tou=.4, room=1., import_kw=FUSE_KW),
        # locally balanced microgrids (the user, 2026-11-30, night: "MGs may tend to exchange less energy through PCC,
        # using local balance; we can call them to DR or produce more"; then: "they can buy and sell, just do not
        # want"): every microgrid balances itself first (self-consumption, no time-of-use arbitrage) with a 4-hour
        # battery, and buys or sells only what the battery cannot cover or take; a share `no_surplus` never sells
        # (Spain's self-consumption without surplus: an anti-export device curtails the PV). The same 3-6 kW go to
        # the DSO's calls, under which they exchange more. Passive data then say less and the calls say much
        "mg_balanced": dict(share=.6, kwp=(2., 4.), bat_kw=(3., 6.), hours=4., tou=0., room=1., import_kw=FUSE_KW,
                            no_surplus=0.),
        "mg_balanced_ns": dict(share=.6, kwp=(2., 4.), bat_kw=(3., 6.), hours=4., tou=0., room=1., import_kw=FUSE_KW,
                               no_surplus=.3),
        "mg_balanced_all_ns": dict(share=.6, kwp=(2., 4.), bat_kw=(3., 6.), hours=4., tou=0., room=1.,
                                   import_kw=FUSE_KW, no_surplus=1.)}   # the first design check's setting (all without surplus)
PV_DAYS = (59, 304)                   # the PV window starts between 1 March and 31 October (days of 2019, from 0)
PV_DIR = Path(__import__("os").environ.get("STANDALONE_DATA", Path(__file__).resolve().parents[2]/"data"))/"pvgis_oviedo_2019"   # standalone/data (setup_data.py)
# A case's data do not depend on its length (the user, 2026-12-03: "whenever we need a specific length of data, on the
# same seed, we should have the same data"): hour h of a 4-day case is hour h of the 8-day case and of the 9-day case,
# so x + 1 and (x + 1) + 0 compare on the same days for any x. Every random draw covers the 8-day case's DATA_HOURS
# (8 days and the spare day, drawn as before, bit for bit) and is cut to the case's hours; a longer case draws each
# later day from that day's own stream (later_days). Before this (data_check.py), a case of another length redrew the
# PCC voltage's noise and, in the M cases, could start its PV window a day earlier.
DATA_HOURS = 192+24


def later_days(key, hours):
    """The random streams of the days after DATA_HOURS that `hours` hours of a draw need: day d from [*key, 1, d]."""
    return [np.random.default_rng([*key, 1, d]) for d in range(max(0, -(-(hours-DATA_HOURS)//24)))]


@lru_cache(maxsize=1)
def pv_profiles():
    """(3, 8760) kW per kWp, hours of 2019 in Spanish local time (CET, CEST 31 March - 27 October): PVGIS's hourly
    series (data_external/pvgis_oviedo_2019/SOURCE.txt) for east, south and west roofs. PVGIS stamps hours in UTC."""
    import re
    out = np.zeros((3, 8760))
    dst = (24*89+1, 24*299+1)                 # UTC hours when CEST starts and ends in 2019
    for j, name in enumerate(("east", "south", "west")):
        rows = [r for r in (PV_DIR/f"{name}.csv").read_text().splitlines() if re.match(r"\d{8}:\d{4},", r)]
        w = np.array([float(r.split(",")[1]) for r in rows])/1000.
        assert len(w) == 8760, (name, len(w))
        for k in range(8760):
            local = k+1+(dst[0] <= k < dst[1])
            if local < 8760:
                out[j, local] = w[k]
    return out
MIXES = {"base": (.15, .55, .30),     # shares of child kinds: home, lateral, split
         "dense": (.50, .35, .15),
         "street": (.70, .20, .10)}


@dataclass(frozen=True)
class Case:
    kids: tuple                     # per cabinet child: (k,) k homes (k = 1: one home), or (a, b) a split lateral
    roots: tuple = ()               # ((child indices, r ohm, parent root index or -1 for the cabinet), ...)
    label: str = ""
    seed: int = 0
    hours: int = 192
    excitation: float = .32
    load_kw: float = 1.5
    v_noise: float = 5e-4
    shared: tuple = ()              # node_study's interface: no hidden segment here
    r_shared: float = 0.
    cabinet: tuple = ()             # the cabinet of each child (several cabinets, each on its own cable from the
                                    # transformer); () = one cabinet
    profiles: tuple = ()            # real loads: one EDP customer per meter (indices into the pool); () = synthetic
    pool: str = ""                  # 'dev' or 'test' (topo.cases.edp)
    start: int = 0                  # first hour of the profiles used
    scale: float = 1.
    topo: int = 0                   # a fixed topology (make_main): cable draws from it, loads from the seed
    hidden: tuple = ()              # E8: (place, share, kind) of one unmetered load, the hidden source; () = none
    single_scale: float = 1.        # the load of the single connections (children of kind (1,)) times this
    single_flex_kw: float = 0.      # > 0: the single connections take part in probing with this much (node_probe)
    der: str = ""                   # microgrid PCC nodes (DERS[der], the M layouts); "" = plain homes
    twin: str = ""                  # the label whose random streams this case shares (an M case: its A case)

    @property
    def n(self):
        return sum(sum(k) for k in self.kids)

    @property
    def blocks(self):               # node_study.Meters seeds its gains with (seed, blocks, per)
        return len(self.kids)

    @property
    def per(self):
        return 0

    @property
    def name(self):
        tag = f"_h{self.hidden[0]}{round(100*self.hidden[1])}{self.hidden[2]}" if self.hidden else ""
        return f"main_{self.label}{tag}_n{self.n}_s{self.seed}"

    @property
    def key(self):
        """An integer for this feeder's random streams (feeders with real loads are drawn whole, one by one)."""
        return zlib.crc32(f"{self.twin or self.label}|{self.seed}".encode())

    def mg(self):
        """The microgrid nodes (DERS[der]), drawn per node from the case's own stream: (is a microgrid, PV kWp, the
        roof's orientation (0 east, 1 south, 2 west), battery kW, battery kWh, on the time-of-use schedule)."""
        d, n = DERS[self.der], self.n
        rng = np.random.default_rng([SEED, 17, self.key])
        is_mg = rng.random(n) < d["share"]
        kwp = np.where(is_mg, rng.uniform(*d["kwp"], n), 0.)
        orient = rng.choice(3, n, p=(.25, .5, .25))
        bat = np.where(is_mg, rng.uniform(*d["bat_kw"], n), 0.)
        tou = is_mg & (rng.random(n) < d["tou"])
        return is_mg, kwp, orient, bat, bat*d["hours"], tou

    def mg_room(self):
        """kW each meter can move for an hour's order: DERS[der]['room'] of its battery's power (0 at plain homes)."""
        return self.mg()[3]*DERS[self.der]["room"] if self.der else np.zeros(self.n)

    def mg_net(self, p):
        """The PCC's net power (kW, quarter-hours x meters) from the loads' p: minus the PV, plus the battery. PV: the
        PVGIS series of Oviedo, 2019 (pv_profiles), for the node's roof orientation, from a day drawn per case between
        PV_DAYS[0] and PV_DAYS[1] - 10 (whatever the case's length: DATA_HOURS), times its kWp, with 5% per-node
        noise (shading, soiling; one draw, so its first hours are the same at any length). Batteries start half full;
        self-consumption charges from the surplus and discharges while importing; the time-of-use schedule (the
        2.0TD tariff's off-peak night and evening peak) charges at half power 02:00-06:00 and covers the node's own
        import 18:00-22:00 (no export). Unity power factor."""
        is_mg, kwp, orient, bat, kwh, tou = self.mg()
        no_surplus = is_mg & (np.random.default_rng([SEED, 19, self.key]).random(self.n)
                              < DERS[self.der].get("no_surplus", 0.))
        rng = np.random.default_rng([SEED, 18, self.key])
        T = len(p)
        hod = (np.arange(T)//4) % 24+.5
        day0 = int(rng.integers(PV_DAYS[0], PV_DAYS[1]-DATA_HOURS//24))
        sun = np.repeat(pv_profiles()[orient][:, 24*day0:24*day0+T//4].T, 4, axis=0)
        net = p-sun*kwp[None, :]*np.clip(1+.05*rng.normal(size=p.shape), 0., None)
        soc = kwh/2
        for t in range(T):
            h = hod[t]-.5
            want = np.where(net[t] < 0, np.minimum(-net[t], bat), -np.minimum(np.clip(net[t], 0., None), bat))
            sched = np.where(2 <= h < 6, bat/2, np.where(18 <= h < 22, -np.minimum(np.clip(net[t], 0., None), bat),
                                                          0.))
            b = np.where(tou, sched, want)
            b = np.clip(b, -soc/.25, (kwh-soc)/.25)
            if "import_kw" in DERS[self.der]:            # the controller keeps the PCC within its contracted power
                b = np.minimum(b, np.maximum(DERS[self.der]["import_kw"]-net[t], 0.))
            soc = soc+.25*b
            net[t] += b
            if no_surplus.any():                         # the anti-export device curtails the PV the battery cannot take
                net[t] = np.where(no_surplus, np.maximum(net[t], 0.), net[t])
        return net

    def loads(self, extra_hours=24):
        """node_study.loads for real profiles: each meter's EDP customer, hourly kW times `scale`, held over the four
        quarter-hours with 4% noise; Q at the dataset's power factor 0.95; the PCC voltage as node_study's. With
        `der`, P is the microgrid PCC's net power (mg_net); Q stays the loads' (the DERs run at unity power
        factor)."""
        p, v0 = self.demand(extra_hours)
        if self.der:
            return self.mg_net(p*BASE_KW)/BASE_KW, p*TAN_PF, v0
        return p, p*TAN_PF, v0

    def demand(self, extra_hours=24):
        """The meters' own consumption before any DER (pu, quarter-hours x meters) and the PCC voltage: each meter's EDP
        customer, hourly kW times `scale`, held over the four quarter-hours with 4% noise (loads() and, for sizing the
        hour's orders, probe_cert.order_cap: a DR programme sizes its calls by the customers' demand). The noises are
        drawn for DATA_HOURS (the load's, then the voltage's) and for each later day from its own stream, then cut to
        the case's hours: the same data at any length."""
        H = self.hours+extra_hours
        x = np.minimum(pool_profiles(self.pool)[np.array(self.profiles)][:, self.start:self.start+H].T*self.scale,
                       FUSE_KW)
        x[:, self.singles()] *= self.single_scale
        key = [SEED, 14, self.key]
        rng = np.random.default_rng(key)
        e, z = rng.normal(size=(4*DATA_HOURS, self.n)), rng.normal(size=DATA_HOURS)
        for day in later_days(key, H):
            e, z = np.vstack([e, day.normal(size=(96, self.n))]), np.concatenate([z, day.normal(size=24)])
        p = np.repeat(x, 4, axis=0)*np.clip(1+.04*e[:4*H], .5, 1.5)/BASE_KW
        t = np.arange(4*H)
        v0 = 1.02+.002*np.sin(2*np.pi*(t/96-.3))+.001*z[:H].repeat(4)
        return p, v0

    def source_host(self):
        """E8: the bus the hidden source hangs from (on its own 0.02 ohm cable to bus 900): 'board' the LV board (bus
        1), 'cabinet' the first cabinet's bus, 'end' the sub-lateral bus of the first split lateral behind the first
        cabinet (else the bus of its first lateral)."""
        place = self.hidden[0]
        if place == "board":
            return 1
        if place == "cabinet":
            return 200
        inside = self.roots[0][0]
        split = [j for j in inside if len(self.kids[j]) == 2]
        return 300+split[0] if split else 100+[j for j in inside if self.kids[j] != (1,)][0]

    def hidden_load(self, extra_hours=24):
        """E8: the hidden source's quarter-hour P and Q (pu) at bus 900, with `share` of the metered mean power:
        'homes'   round(share n) EDP customers of the same pool that are not metered here (same days, times scale,
                  fuse cap, 4% noise), their sum scaled to the share;
        'lights'  street lights, constant from 18:00 to 07:00;
        'charger' a charger of 7, 11 or 22 kW (the smallest that reaches the share in 10 h), one session a day
                  starting between 18:00 and 22:00, as long as the share needs.
        Q at power factor 0.95. The share is of the metered mean over DATA_HOURS and every draw covers at least
        DATA_HOURS, cut to the case's hours: the same source at any length. Returns (900, p, q)."""
        _, share, kind = self.hidden
        H = self.hours+extra_hours
        R = max(H, DATA_HOURS)
        target = share*float(self.loads(DATA_HOURS-self.hours)[0].sum(1).mean())
        rng = np.random.default_rng([SEED, 16, self.key])
        if kind == "homes":
            pool = pool_profiles(self.pool)
            free = np.setdiff1d(np.arange(pool.shape[0]), self.profiles)
            who = rng.choice(free, max(1, round(share*self.n)), replace=False)
            x = np.minimum(pool[who][:, self.start:self.start+R].T*self.scale, FUSE_KW).sum(1)
            p = np.repeat(x, 4)*np.clip(1+.04*rng.normal(size=4*R), .5, 1.5)/BASE_KW
            p = (p*(target/p[:4*DATA_HOURS].mean()))[:4*H]    # their real shape, at the share's mean
        elif kind == "lights":
            hour = (np.arange(4*H)//4) % 24
            p = ((hour >= 18) | (hour < 7))*target*24/13
        else:
            kw = next(k for k in (7., 11., 22., 1e9) if target*24/(k/BASE_KW) <= 10.)/BASE_KW
            length = int(round(4*min(target*24/kw, 10.)))
            p = np.zeros(4*H+96)
            for d in range(-1, H//24+1):       # from the evening before the first day
                a = 4*(24*d+18)+int(rng.integers(0, 17))
                p[max(a, 0):max(a+length, 0)] = kw
            p = p[:4*H]
        return 900, p, p*TAN_PF

    def source_lines(self):
        """E8: the true meter groupings above the hidden source, smallest first (its place is the first one, or the
        LV board when there is none)."""
        net, labels = self.network()
        parent = {e["to_bus"]: e["from_bus"] for e in net["branches"]}
        below = {}
        for i, b in enumerate(labels):
            while b in parent:
                below.setdefault(b, set()).add(i)
                b = parent[b]
        true, out, b = set(self.truth()[0]), [], self.source_host()
        while b in parent:
            g = tuple(sorted(below.get(b, ())))
            if g in true and g not in out:
                out.append(g)
            b = parent[b]
        return out

    def truth_leaves(self):
        """E8: the true lines over the meters and the source (leaf n): the source joins the lines above it."""
        src = set(self.source_lines()) if self.hidden else set()
        return [(*C, self.n) if C in src else C for C in self.truth()[0]]

    def kid_meters(self):
        out, i = [], 0
        for k in self.kids:
            out.append(tuple(range(i, i+sum(k))))
            i += sum(k)
        return out

    def singles(self):
        """The meters of the single connections (children of kind (1,))."""
        return [m[0] for k, m in zip(self.kids, self.kid_meters()) if k == (1,)]

    def root_lines(self):
        km = self.kid_meters()
        return [tuple(sorted(i for j in kids for i in km[j])) for kids, _, _ in self.roots]

    def truth(self):
        """(true groupings, the same without the root lines, None): node_study.truth's form. With several cabinets,
        each cabinet's meters are a group too (its cable from the transformer)."""
        km = self.kid_meters()
        laterals = [m for m in km if len(m) >= 2]
        subs = [m[:k[0]] for k, m in zip(self.kids, km) if len(k) == 2 and k[0] >= 2]
        cabinets = [tuple(i for j, m in enumerate(km) if self.cabinet[j] == c for i in m)
                    for c in range(self.cabinets)] if self.cabinets > 1 else []
        flat = canonical([*laterals, *subs, *(m for m in cabinets if len(m) >= 2)])
        return canonical([*flat, *self.root_lines()]), flat, None

    @property
    def cabinets(self):
        return max(self.cabinet)+1 if self.cabinet else 1

    def cabinet_bus(self, j):
        """The bus of child j's cabinet: bus 1 with one cabinet, 10 + c with several."""
        return 1 if self.cabinets == 1 else 10+self.cabinet[j]

    def parent(self, j):
        """The bus feeding child j: the deepest root line holding it, else its cabinet."""
        inside = [k for k, (kids, _, _) in enumerate(self.roots) if j in kids]
        return 200+min(inside, key=lambda k: len(self.roots[k][0])) if inside else self.cabinet_bus(j)

    def network(self):
        """The circuit for physics.power_flow and the meter bus labels. Cable draws depend on the children and the
        seed only, so the five feeders of a seed and width share them."""
        rng = np.random.default_rng([SEED, 12, self.topo] if self.topo else [SEED, 12, self.key] if self.profiles
                                    else [SEED, 12, len(self.kids), self.n, self.seed])
        labels = list(range(1000, 1000+self.n))
        lines = []

        def edge(a, b, r, x=None):
            lines.append(dict(from_bus=a, to_bus=b, r_ohm=float(r), x_ohm=float(.4*r if x is None else x),
                              status=True))
        if self.cabinets == 1:
            edge(0, 1, TRUNK[0], TRUNK[1])
        for c in range(self.cabinets if self.cabinets > 1 else 0):
            edge(0, 10+c, TRUNK[0], TRUNK[1])
        for k, (kids, r, parent) in enumerate(self.roots):
            edge(self.cabinet_bus(kids[0]) if parent < 0 else 200+parent, 200+k, r)
        for j, (kind, meters) in enumerate(zip(self.kids, self.kid_meters())):
            lat, sub = rng.uniform(.03, .05), rng.uniform(.035, .05)
            service = rng.uniform(.015, .025, len(meters))
            if kind == (1,):
                edge(self.parent(j), labels[meters[0]], service[0])
                continue
            edge(self.parent(j), 100+j, lat)
            a = kind[0] if len(kind) == 2 else 0
            if a:
                edge(100+j, 300+j, sub)
            for t, i in enumerate(meters):
                edge(300+j if t < a else 100+j, labels[i], service[t])
        if self.hidden:                         # E8: after every draw, so the twins share their cables
            edge(self.source_host(), 900, .02)
        buses = sorted({e[k] for e in lines for k in ("from_bus", "to_bus")})
        return dict(root_bus=0, buses=[dict(bus_id=b) for b in buses], branches=lines, base_kv=BASE_KV,
                    base_mva=BASE_MVA), labels


@lru_cache(maxsize=2)
def pool_profiles(name):
    from topo.cases.edp import load_pool
    return load_pool(name)[0]


def draw_kids(width, seed, mix="base", key=None):
    rng = np.random.default_rng([SEED, 11, width, seed] if key is None else [SEED, 11, key])
    share = MIXES[mix]
    kids = []
    for _ in range(width):
        u = rng.random()
        if u < share[0]:
            kids.append((1,))
        elif u < share[0]+share[1]:
            kids.append((int(rng.integers(3, 5)),))
        else:
            kids.append((3, int(rng.integers(1, 3))))
    return tuple(kids)


# ------------------------------------------------------------------ the main case: cabinets carry most homes
# The user (2026-11-29): a feeder whose every home sits behind one cabinet is not a reasonable identification case
# (that cabinet's cable carries all the meters, so there is nothing to find). Reasonable: about 70% or more of the
# homes are supplied through 1 or 2 cabinets, each fed by a short cable from the transformer's LV board; the other
# homes are connected directly. In the real EDP networks outside Stage M, the two largest feeders of a transformer
# carry a median 72% of its customers (6 of 12 transformers 70% or more).
# One fixed topology per layout (drawn once from the layout's name); the load data change between evaluations: each
# evaluation draws its own customers and days (the user: "we can even just set a single topology, but change the load
# data").
#   children: the children at the LV board level (homes, laterals, split laterals, drawn as before);
#   cabinets: (children behind the cabinet, parent cabinet index or -1 for the LV board), in order.
MAIN = {"A1": dict(children=16, cabinets=((12, -1),), r=.0025,
                   note="one cabinet with 12 of the 16 children (75%); 4 children directly on the LV board"),
        "A2s": dict(children=20, cabinets=((15, -1), (8, 0)), r=.0025,
                    note="two cabinets in series: the first carries 15 of 20 children (75%), the second, fed from "
                         "the first, 8 of them; 5 children directly on the LV board"),
        "A2s2": dict(children=20, cabinets=((15, -1), (10, 0)), r=.0025, topo="A2s",
                     note="A2s with a larger second cabinet (10 of the first cabinet's 15 children); iteration 2 "
                          "on seed 81, after the second cabinet's line was left uncertified"),
        "A2p": dict(children=20, cabinets=((8, -1), (7, -1)), r=.0025,
                    note="two cabinets side by side, 8 and 7 of 20 children (75%); 5 directly on the LV board"),
        # iteration 3 (seed 81): the second cabinet's line was blocked by single homes on their own service
        # cables next to it (one-meter gap 4.3-4.6 against m = 4.6). Cabinets feed laterals; single homes are
        # connected directly to the LV board. Same networks (children and cables) as A1, A2s, A2p.
        "A1b": dict(children=16, cabinets=((12, -1),), r=.0025, topo="A1", singles_direct=True,
                    note="A1 with the single homes on the LV board: the cabinet feeds 12 laterals"),
        "A2s3": dict(children=20, cabinets=((15, -1), (10, 0)), r=.0025, topo="A2s", singles_direct=True,
                     note="A2s2 with the single homes on the LV board"),
        "A2p2": dict(children=20, cabinets=((8, -1), (7, -1)), r=.0025, topo="A2p", singles_direct=True,
                     note="A2p with the single homes on the LV board"),
        "N0": dict(children=16, cabinets=(), r=0.,
                   note="control: no cabinet, every child directly on the LV board"),
        # Microgrid PCC nodes (DERS["mg"]); each the twin of an A case: the same network, customers, days and noise
        "M1": dict(children=16, cabinets=((12, -1),), r=.0025, topo="A1", twin="A1", der="mg_balanced",
                   note="A1 with microgrid PCC nodes"),
        "M2s": dict(children=20, cabinets=((15, -1), (10, 0)), r=.0025, topo="A2s", twin="A2s2", der="mg_balanced",
                    note="A2s2 with microgrid PCC nodes"),
        "M2p": dict(children=20, cabinets=((8, -1), (7, -1)), r=.0025, topo="A2p", twin="A2p", der="mg_balanced",
                    note="A2p with microgrid PCC nodes"),
        "M0": dict(children=16, cabinets=(), r=0., topo="N0", twin="N0", der="mg_balanced",
                   note="N0 with microgrid PCC nodes (control)")}


def make_main(layout, seed, index=0, pool="dev", scale=LOAD_SCALE):
    """One evaluation of a main-case layout: its fixed topology with loads drawn for (seed, index)."""
    spec = MAIN[layout]
    topo = zlib.crc32(f"main|{spec.get('topo', layout)}".encode())
    kids = draw_kids(spec["children"], 0, key=topo)
    rng = np.random.default_rng([SEED, 13, topo])
    order = [int(j) for j in rng.permutation(spec["children"])]
    if spec.get("singles_direct"):              # single homes last, so they stay on the LV board
        order = sorted(order, key=lambda j: kids[j] == (1,))
    roots = []
    for size, parent in spec["cabinets"]:
        pool_of = order if parent < 0 else [j for j in order if j in roots[parent][0]]
        taken = {j for k, (c, _, p) in enumerate(roots) if p == parent for j in c}
        free = [j for j in pool_of if j not in taken]
        roots.append((tuple(sorted(free[:size])), float(spec["r"]), parent))
    label = f"edp_{pool}_{layout}_{index}"
    twin = f"edp_{pool}_{spec['twin']}_{index}" if "twin" in spec else ""
    key = zlib.crc32(f"{twin or label}|{seed}".encode())
    n = sum(sum(k) for k in kids)
    lr = np.random.default_rng([SEED, 15, key])
    profiles = tuple(int(i) for i in lr.choice(pool_profiles(pool).shape[0], n, replace=False))
    days = (pool_profiles(pool).shape[1]-1-(192+24))//24
    return Case(kids=kids, roots=tuple(roots), label=label, seed=seed, profiles=profiles, pool=pool,
                start=24*int(lr.integers(0, days+1)), scale=scale, topo=topo, der=spec.get("der", ""), twin=twin)


# ------------------------------------------------------------------ run: three arms end to end
def limits(name):
    """Solver limits: 'short' (node_pipeline.SHORT, every N test so far), 'mid' (60 s per tree and node solve, 30 s
    per flip test) or 'full' (the protocol's: identify.Settings defaults)."""
    from dataclasses import replace
    from topo.runs.node_pipeline import FULL, SHORT
    return {"short": SHORT, "full": FULL,
            "mid": replace(SHORT, short_seconds=60, long_seconds=60, flip_seconds=30, node_seconds=60,
                           start_seconds=5)}[name]


def arm_settings(st):
    """B: Algorithm 1 without the node MIQP (wide nodes skipped); L: a greedy union search at wide nodes in its place
    (search.greedy_union), same price; D: the method (node MIQP at wide nodes, warm-started from the greedy union,
    gamma 0.5). All with the line swap."""
    from dataclasses import replace
    B = replace(st, wide_node_miqp=False, node_swap=True)
    D = replace(st, node_gamma=.5, node_swap=True, node_warm=True)
    return {"B": B, "L": replace(st, wide_node_greedy=True, node_gamma=.5, node_swap=True), "D": D,
            "B0": B, "D0": D,     # E8: B and D with the PCC ignored (one() passes no PCC power)
            "N": replace(D, labels=False),                          # D without labels and anchors (2026-12-02)
            "P": replace(D, first_extra=9.2, vote_credit=9.2/9),   # D with the first solve's price: +2m less 2m/9
            # S (2026-12-02, the user): a start for the node MIQP, not a complete tree: the pool keeps lines with at
            # least 3 builder votes, line 3's tree MIQP gets 900 s (one worker per core on the server; SL: 1200 s on
            # this PC), no labels (they changed no tree in 4 of 4 traced pairs); passes of line generation, the tree
            # MIQP over the pass's lines and the added ones, and swaps, repeated until one changes nothing (at most 8).
            # S2: S with the one-meter polish and prune inside each pass.
            "S": replace(D, labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True,
                         select_loop=True),
            "SL": replace(D, labels=False, first_votes=3, first_seconds=1200., rounds=8, until_stable=True,
                          select_loop=True),
            "S2": replace(D, labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True,
                          select_loop=True, loop_prune=True)}
            # per builder vote, so a line all nine builders hold pays the usual price and a one-vote line 8.2 more


PRUNE = True        # development (seed 81): the proposed arm ends with prune(); rows record what it removed
DECIDED = True      # Algorithm 1's last step for basic and proposed and inside probing (2026-11-30, night; decided by me
                    # when the user asked me to): the decided tree, node_probe2.decided (a line kept only when its removal
                    # costs at least m). Not the builders: they are reported as they are. Not with a hidden source (E8).
KEEP_BETTER = True  # probing days keep the day's starting tree when Algorithm 1's rerun scores worse (node_probe2)
AGG_SHARE = .25     # an hour's orders move at most 25% of the feeder's mean hourly load (iteration 4)
ORDER_RULE = "shortlist"  # the hour's order: exact over the 6 most informative customers (iteration 5)
DEVICES = 0         # candidate (2026-11-30): temporary flexible devices per probing day at the most open meters (node_probe2)
KEEP_MARGIN = 0.    # candidate (2026-11-30, not yet run): M = a probing day changes the tree only by a decided margin


def prune(model, tree, gamma=.5, K=9):
    """Drop lines that no longer pay their price: while some line's removal raises H by less than the extra price of
    its node (gamma ln(2^c - c - 2) at nodes wider than K children, 0 at narrower ones; the base price is in H), remove
    the one with the smallest margin. Pricing only adds lines, so a line added early can stop paying once a later line
    explains the same data. Returns (tree, removed lines)."""
    import math
    from topo.method.sets import basis, children
    from topo.runs.node_study import score
    tree, removed = [tuple(C) for C in canonical(tree)], []
    while True:
        h = score(model, tree)
        worst = None
        for C in tree:
            rest = [D for D in tree if D != C]
            fam = canonical([*basis(model.leaves), *rest])
            parent = min((v for v in fam if set(C) < set(v)), key=len)
            c = len(children(fam, model.leaves)[parent])
            price = gamma*math.log(2**c-c-2) if c > K else 0.
            margin = score(model, rest)-h-price
            if margin < 0 and (worst is None or margin < worst[0]):
                worst = (margin, C)
        if worst is None:
            return tree, removed
        tree = [D for D in tree if D != worst[1]]
        removed.append(worst[1])


def right_paths(tree, f, meters=None):
    """Meters whose set of lines (their path to the transformer) is the true one: (right, of how many)."""
    true = set(map(tuple, f.truth()[0]))
    tree = set(map(tuple, canonical([tuple(C) for C in tree])))
    meters = range(f.n) if meters is None else meters
    ok = [{C for C in tree if i in C} == {C for C in true if i in C} for i in meters]
    return sum(ok), len(ok)


PROBE_LIMITS = "mid"   # Algorithm 1 inside probing (start of the ladder, end of each day): the proposed arm's settings
                       # with these limits (probe_settings' arm, D unless a run says otherwise). Until 2026-11-30
                       # (iterations 1-5) it was node_probe2's default, node_roots_e2e.settings(SHORT)["D"]: 20 s tree
                       # solves, a 30 s node MIQP, no warm start.


def probe_settings(budget, switches=(), arm="D"):
    """Set node_probe2's switches in this worker: the budget (homes per order, CNY per hour, CNY per day, CNY per
    resolved question), the order rule and cap, pruning and keep-better, and Algorithm 1's settings: arm `arm` with
    PROBE_LIMITS (until 2026-12-02 always arm D, also in runs of another arm).
    switches: v1 (the earlier day) and its candidates (devices, keep_margin, pf_orders, backoff, moves_first); for the
    certificate-driven day, devices (the plug-in device sensitivity; off by default). The certificate-driven day keeps the day's leader unless Algorithm 1's rerun
    beats it by m (node_probe2.refit with KEEP_MARGIN = m)."""
    from topo.method import probe as P
    from topo.runs import node_probe, node_probe2, probe_cert, probe_order_exact
    homes, hour, day, value = budget
    node_probe2.HOMES = int(homes)
    probe_order_exact.HOMES = int(homes)    # the certificate-driven day's orders (before 2026-12-01 this stayed at the
                                            # module's 12 whatever the budget said; the user kept 12)
    node_probe2.CAPS[node_probe2.ARM] = (float(hour), float(day))
    node_probe.PS = P.ProbeSettings(psi=float(value)/node_probe.M)
    node_probe2.KEEP_BETTER = KEEP_BETTER
    node_probe2.AGG_SHARE = AGG_SHARE
    node_probe2.ORDER_RULE = ORDER_RULE
    node_probe2.DEVICES = DEVICES
    node_probe2.KEEP_MARGIN = KEEP_MARGIN
    node_probe2.PREV_POLISH = 1e-3
    node_probe2.ORDER_TAN, node_probe2.BACKOFF, node_probe2.MOVES_FIRST = 0., False, False   # switches turn them on
    node_probe2.PRUNE_DAYS = PRUNE
    node_probe2.ST = arm_settings(limits(PROBE_LIMITS))[arm]
    v1 = "v1" in switches
    node_probe2.DECIDED = DECIDED and not v1
    if not v1:
        node_probe2.KEEP_MARGIN = node_probe2.M
        node_probe2.PREV_POLISH = node_probe2.M         # the day's end moves a meter only on decided evidence
    probe_cert.DEVICES = 2 if "devices" in switches and not v1 else 0      # a labelled sensitivity (no_devices: the
    for s in switches if v1 else ():                                        # default, kept for rows of 2026-11-30)
        if s != "v1":
            setattr(node_probe2, *{"devices": ("DEVICES", 2), "keep_margin": ("KEEP_MARGIN", node_probe2.M),
                                   "pf_orders": ("ORDER_TAN", TAN_PF), "backoff": ("BACKOFF", True),
                                   "moves_first": ("MOVES_FIRST", True)}[s])
