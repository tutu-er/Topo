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
    python -m ptid.runs.main_cases show --seeds 81            # the feeders and the true evidence of every line
    python -m ptid.runs.main_cases run --seeds 81 --limits mid --out experiments/node_miqp/main_mid_dev.jsonl
                                                              # basic (B) and proposed (D), end to end
    python -m ptid.runs.main_cases summary
    python -m ptid.runs.main_cases probe --seeds 81 --workers 6   # N10's equal-data probing on the proposed trees
    python -m ptid.runs.main_cases ladder                         # basic, proposed, proposed with probing
E8, the hidden source (twins of A1 and A2p with one unmetered load):
    python -m ptid.runs.main_cases hidden-check --layouts A1 --per-seed 1 --out experiments/node_miqp/hidden_check_dev.jsonl
    python -m ptid.runs.main_cases run --hidden --seeds 81 --per-seed 2 --limits mid --pool dev \\
        --out experiments/node_miqp/hidden_dev.jsonl              # B, D (PCC used) and B0, D0 (PCC ignored)
    python -m ptid.runs.main_cases hidden-summary --out experiments/node_miqp/hidden_dev.jsonl
"""
from __future__ import annotations

import argparse
import math
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from functools import lru_cache
import os
from pathlib import Path
import zlib

import numpy as np

from ptid.method import model as model_module
from ptid.method.sets import canonical
from ptid.runs.node_study import BASE_KV, BASE_KW, BASE_MVA, SEED, TRUNK, read_rows, write_row

HERE = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"
OUT = HERE/"main_dev.jsonl"
PROBE_OUT = HERE/"main_probe_dev.jsonl"
CHECK_OUT = HERE/"main_design.jsonl"
WIDTHS = (12, 16, 20)
R_LEVELS = (.0025, .0035)                # synthetic-load runs; the main case uses MAIN_R
MAIN_R = (.002, .0025, .003)              # the main case (layouts a, c): from the development scan
SHARES = dict(one=(.7,), chain=(.8, .5))
LAYOUTS = {"a": dict(cabinets=1, width=12),     # the user's choice (2026-11-29), figures/main_case_structure.png
           "c": dict(cabinets=2, width=10)}
LOAD_SCALE = 3.                      # real (EDP) home profiles times 3: houses, mean about 0.7 kW
TAN_PF = float(np.tan(np.arccos(.95)))  # 0.95: every load's power factor until 2026-12-06 (Case.pf = ())
PF_RANGE = (.90, .99)                 # each meter's power factor, drawn per meter and hour (uniform), as E15's
                                      # feeders draw theirs (feeder_case.PF) (the user, 2026-12-06: "0.90-0.99 power
                                      # factors, instead of 0.95?"). With one factor for every load, Q was P times one
                                      # number: the passive data fixed each line's r + x tan(phi) but not r and x
                                      # apart, and a P-only order (a battery at unity power factor) was predicted at
                                      # 0-17% of its response in the A set; one fixed factor per home (72ee8bf)
                                      # separated the shared lines but not each home's own service cable (50-103% at
                                      # the ordering meter) (diagnostics/pf_split_check.py; the M set's PV breaks the
                                      # tie either way)
FUSE_KW = 14.5                        # a house's main fuse (63 A at 230 V): no quarter-hour load above it (until
                                      # 2026-12-06 it capped the hourly value before the quarter-hour noise)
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
PV_DIR = Path(__file__).resolve().parents[3]/"data_external"/"pvgis_oviedo_2019"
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
    pool: str = ""                  # 'dev' or 'test' (ptid.cases.edp)
    start: int = 0                  # first hour of the profiles used
    scale: float = 1.
    topo: int = 0                   # a fixed topology (make_main): cable draws from it, loads from the seed
    hidden: tuple = ()              # E8: (place, share, kind) of one unmetered load, the hidden source; () = none
    single_scale: float = 1.        # the load of the single connections (children of kind (1,)) times this
    single_flex_kw: float = 0.      # > 0: the single connections take part in probing with this much (node_probe)
    der: str = ""                   # microgrid PCC nodes (DERS[der], the M layouts); "" = plain homes
    twin: str = ""                  # the label whose random streams this case shares (an M case: its A case)
    pf: tuple = ()                  # (low, high): each meter's power factor per hour (make_main: PF_RANGE);
                                    # () = every load at 0.95 (E15's feeders; rows made before 2026-12-06)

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

    def tan(self, extra_hours=24):
        """tan(phi) of each meter's load per quarter-hour (4 (hours + extra_hours) x n): a power factor drawn per
        meter and hour, uniform in `pf`, held over the hour's quarter-hours, as E15's feeders draw theirs
        (feeder_case.FeederCase.loads): drawn for DATA_HOURS, later days from their own streams (the same data at
        any length); twin-aware (an M case's homes keep their A twin's factors) and apart from the loads' streams (P
        is the same with or without). TAN_PF (0.95, one number) when `pf` is ()."""
        if not self.pf:
            return TAN_PF
        H = self.hours+extra_hours
        key = [SEED, 20, self.key]
        u = np.random.default_rng(key).uniform(*self.pf, size=(DATA_HOURS, self.n))
        for day in later_days(key, H):
            u = np.vstack([u, day.uniform(*self.pf, size=(24, self.n))])
        return np.tan(np.arccos(u[:H])).repeat(4, axis=0)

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
        quarter-hours with 4% noise; Q at each meter's power factor of the hour (tan: 0.90-0.99 per meter and hour
        since 2026-12-06, 0.95 for all before); the PCC voltage as node_study's. With `der`, P is the microgrid
        PCC's net power (mg_net); Q stays the loads' (the DERs run at unity power factor)."""
        p, v0 = self.demand(extra_hours)
        tan = self.tan(extra_hours)
        if self.der:
            return self.mg_net(p*BASE_KW)/BASE_KW, p*tan, v0
        return p, p*tan, v0

    def fuse_kw(self):
        """The cap on each meter's quarter-hour kW: a house's main fuse (E15's real feeders: per phase of each meter)."""
        return FUSE_KW

    def demand(self, extra_hours=24):
        """The meters' own consumption before any DER (pu, quarter-hours x meters) and the PCC voltage: each meter's EDP
        customer, hourly kW times `scale`, held over the four quarter-hours with 4% noise, at most the main fuse in
        each quarter-hour (`fuse_kw`; FLEX_MODEL.md section 6, 2026-12-06: until then the fuse capped the hourly value
        before the noise, so a quarter-hour could exceed it) (loads() and, for sizing the hour's orders,
        probe_cert.order_cap: a DR programme sizes its calls by the customers' demand). The noises are drawn for
        DATA_HOURS (the load's, then the voltage's) and for each later day from its own stream, then cut to the case's
        hours: the same data at any length."""
        H = self.hours+extra_hours
        x = pool_profiles(self.pool)[np.array(self.profiles)][:, self.start:self.start+H].T*self.scale
        x[:, self.singles()] *= self.single_scale
        key = [SEED, 14, self.key]
        rng = np.random.default_rng(key)
        e, z = rng.normal(size=(4*DATA_HOURS, self.n)), rng.normal(size=DATA_HOURS)
        for day in later_days(key, H):
            e, z = np.vstack([e, day.normal(size=(96, self.n))]), np.concatenate([z, day.normal(size=24)])
        p = np.minimum(np.repeat(x, 4, axis=0)*np.clip(1+.04*e[:4*H], .5, 1.5), self.fuse_kw())/BASE_KW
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
                  starting between 18:00 and 22:00, as long as the share needs;
        'pv'      unregistered rooftop PV (2026-12-02, E5): generation, so p < 0 with mean -share; a sine from 06:00
                  to 19:00, each day's cloudiness drawn (0.5-1 of clear sky) and 10% quarter-hour noise; unity power
                  factor (q = 0).
        Q at power factor 0.95 (an aggregate of loads: their mean factor). The share is of the metered mean over
        DATA_HOURS and every draw covers at least DATA_HOURS, cut to the case's hours: the same source at any
        length. Returns (900, p, q)."""
        _, share, kind = self.hidden
        H = self.hours+extra_hours
        R = max(H, DATA_HOURS)
        target = share*float(self.loads(DATA_HOURS-self.hours)[0].sum(1).mean())
        key = [SEED, 16, self.key]
        rng = np.random.default_rng(key)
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
        elif kind == "pv":
            t = (np.arange(4*R) % 96)/4.
            sun = np.clip(np.sin(np.pi*(t-6.)/13.), 0., None)
            sky, e = rng.random(DATA_HOURS//24+1), rng.normal(size=4*DATA_HOURS)
            for day in later_days(key, R):
                e, sky = np.concatenate([e, day.normal(size=96)]), np.concatenate([sky, day.random(1)])
            x = sun*np.repeat(1.-.5*sky, 96)[:4*R]*np.clip(1+.1*e[:4*R], 0., 2.)
            return 900, (-target*x/x[:4*DATA_HOURS].mean())[:4*H], np.zeros(4*H)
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
    if name.startswith("feeder_"):              # a real feeder's own customers (ptid.runs.feeder_case, E15)
        from ptid.runs.feeder_case import feeder_profiles
        return feeder_profiles(name)
    from ptid.cases.edp import load_pool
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


def make(width, kind, r, seed, mix="base", excitation=.32):
    """One feeder: kind 'control', 'one' or 'chain'; r the root lines' resistance; mix the shares of child kinds;
    excitation the relative size of each home's own hourly load variation (node_study.loads)."""
    kids = draw_kids(width, seed, mix)
    pre = "" if mix == "base" else f"{mix}_"
    post = "" if excitation == .32 else f"_e{excitation:g}"
    if kind == "control":
        return Case(kids=kids, label=f"{pre}w{width}_control{post}", seed=seed, excitation=excitation)
    perm = [int(j) for j in np.random.default_rng([SEED, 13, width, seed]).permutation(width)]
    shares = SHARES[kind]
    outer = tuple(sorted(perm[:round(shares[0]*width)]))
    roots = [(outer, float(r), -1)]
    if len(shares) > 1:
        roots.append((tuple(sorted(perm[:round(shares[1]*width)])), float(r), 0))
    return Case(kids=kids, roots=tuple(roots), label=f"{pre}w{width}_{kind}_r{r:g}{post}", seed=seed,
                excitation=excitation)


def make_edp(width, kind, r, seed, pool="dev", scale=LOAD_SCALE, cabinets=1):
    """One feeder with real loads, drawn whole: its own children, root-line children, cables, customers and days.
    cabinets > 1: that many cabinets, each with `width` children and its own root lines of the given kind, each on its
    own cable from the transformer."""
    label = f"edp_{pool}_" + (f"c{cabinets}_" if cabinets > 1 else "") + f"w{width}_{kind}" + \
        ("" if kind == "control" else f"_r{r:g}")
    key = zlib.crc32(f"{label}|{seed}".encode())
    kids, cab, roots = [], [], []
    for c in range(cabinets):
        sub = zlib.crc32(f"{label}|{seed}|{c}".encode()) if cabinets > 1 else key
        first = len(kids)
        kids += draw_kids(width, seed, key=sub)
        cab += [c]*width
        if kind != "control":
            perm = [first+int(j) for j in np.random.default_rng([SEED, 13, sub]).permutation(width)]
            shares = SHARES[kind]
            top = len(roots)
            roots.append((tuple(sorted(perm[:round(shares[0]*width)])), float(r), -1))
            if len(shares) > 1:
                roots.append((tuple(sorted(perm[:round(shares[1]*width)])), float(r), top))
    kids = tuple(kids)
    n = sum(sum(k) for k in kids)
    rng = np.random.default_rng([SEED, 15, key])
    customers = pool_profiles(pool).shape[0]
    profiles = tuple(int(i) for i in rng.choice(customers, n, replace=False))
    days = (pool_profiles(pool).shape[1]-1-(192+24))//24
    return Case(kids=kids, roots=tuple(roots), label=label, seed=seed, profiles=profiles, pool=pool,
                start=24*int(rng.integers(0, days+1)), scale=scale, cabinet=tuple(cab) if cabinets > 1 else ())


def instances(seeds, widths=WIDTHS, r_levels=R_LEVELS, mix="base", controls=True, excitation=.32, loads="synthetic",
              pool="dev", cabinets=1, layouts=None, kinds=("one", "chain"), per_seed=4):
    if layouts and all(name in MAIN or name.startswith("F") for name in layouts):    # the main case (and E15's real
        # feeders, layouts F...): fixed topologies, loads drawn
        yield from main_instances(seeds, layouts, per_seed, pool)
        return
    if loads == "edp" and layouts:              # the main case: layouts (a) and (c)
        for seed in seeds:
            for name in layouts:
                lay = LAYOUTS[name]
                if controls:
                    yield make_edp(lay["width"], "control", 0., seed, pool, cabinets=lay["cabinets"])
                for kind in kinds:
                    for r in r_levels:
                        yield make_edp(lay["width"], kind, r, seed, pool, cabinets=lay["cabinets"])
        return
    for seed in seeds:
        for w in widths:
            if loads == "edp":
                if controls:
                    yield make_edp(w, "control", 0., seed, pool, cabinets=cabinets)
                for kind in ("one", "chain"):
                    for r in r_levels:
                        yield make_edp(w, kind, r, seed, pool, cabinets=cabinets)
                continue
            if controls:
                yield make(w, "control", 0., seed, mix, excitation)
            for kind in ("one", "chain"):
                for r in r_levels:
                    yield make(w, kind, r, seed, mix, excitation)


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
                start=24*int(lr.integers(0, days+1)), scale=scale, topo=topo, der=spec.get("der", ""), twin=twin,
                pf=PF_RANGE)


def pf_of(rung):
    """The power factors of the data a probing rung ran on (Case.pf): its `pf` (rungs since 2026-12-06), else ()
    (every load at 0.95, as the data were then). A replay of a logged day rebuilds the start's data with it."""
    return tuple((rung or {}).get("pf", ()))


def is_microgrid(name):
    """Whether a case's name is that of a microgrid (M) case: a main layout M..., or a real feeder's layout ending in M
    (F397M, FIEEEM, the screened F101SM). The one rule for every script that has only the name (Case.der says it
    where the case is at hand)."""
    layout = name.split("_feeder_", 1)[1].split("_")[0] if "_feeder_" in name else name.split("_")[3]
    return layout.endswith("M") if "_feeder_" in name else layout.startswith("M")


def main_instances(seeds, layouts, per_seed=4, pool="dev"):
    for seed in seeds:
        for layout in layouts:
            for i in range(per_seed):
                if layout.startswith("F"):              # E15: a real EDP feeder (ptid.runs.feeder_case)
                    from ptid.runs.feeder_case import make_feeder
                    yield make_feeder(layout, seed, i)
                else:
                    yield make_main(layout, seed, i, pool)


# ------------------------------------------------------------------ E8: a hidden source (one unmetered load)
# The PCC meter reads more than the meters and the losses: unmetered homes, street lights or a charger. The method
# models it when the gate's share is 1% or more, as one more leaf (identify, line 0), placed with the tree. Twins: each
# evaluation without the source and with it at each place and share; the same customers, days and meter errors.
HIDDEN_LAYOUTS = ("A1", "A2p")
HIDDEN_PLACES = ("cabinet", "end", "board")
HIDDEN_SHARES = (.05, .10)
HIDDEN_KINDS = ("homes", "lights", "charger")
HIDDEN_ARMS = ("B", "D", "B0", "D0")   # with the PCC (the gate decides), then the PCC ignored


def hidden_instances(seeds, layouts=HIDDEN_LAYOUTS, per_seed=2, pool="dev", places=HIDDEN_PLACES,
                     shares=HIDDEN_SHARES, controls=True, kind=None):
    """E8's twins: the evaluation without the source (controls=True), then one twin per place and share. The source's
    kind follows the layout's place in HIDDEN_LAYOUTS and the evaluation index (A1: homes, lights; A2p: charger,
    homes with two draws), or is `kind` for every twin (E5's generation twins: 'pv')."""
    from dataclasses import replace
    for seed in seeds:
        for layout in layouts:
            li = HIDDEN_LAYOUTS.index(layout) if layout in HIDDEN_LAYOUTS else 0
            for i in range(per_seed):
                f = make_main(layout, seed, i, pool)
                if controls:
                    yield f
                what = kind or HIDDEN_KINDS[(2*li+i) % len(HIDDEN_KINDS)]
                for place in places:
                    for share in shares:
                        yield replace(f, hidden=(place, share, what))


def source_report(m, lines, tree, out, revised):
    """E8: where an arm put the source. The revised Algorithm 1 (S, SL, S2) reports it on its final lines, as its line
    19 states (node_probe2.load_place: the path and the place gap over every move of the load, decided at m; and
    place_costs on the final meter tree); the earlier arms report it as identify left it. Returns dict(path, places
    [(gap, place)], evidence and, for the revised arms, gap and decided)."""
    if not revised:
        return dict(path=[list(g) for g in out["path"] if g], places=out["places"], evidence=out.get("evidence"))
    from ptid.method.identify import place_costs
    from ptid.runs.node_probe2 import load_place
    place = load_place(m, lines)
    return dict(path=place["path"], places=[(g, D) for g, D, _ in place_costs(m, tree)], gap=place["gap"],
                decided=place["decided"], evidence=out.get("evidence"))


def hidden_check_one(f):
    """E8 design check (no search): the gate, the true place's rank among the load places of the true meter tree,
    and each cabinet cable's true evidence with the source modelled and with the PCC ignored."""
    from ptid.method.identify import place_costs
    from ptid.method.model import Model, balance, load_share
    from ptid.runs.node_study import Simulator, feeder_dict, model_of, score
    data = Simulator(f).history()
    model, load = model_of(data)
    plain = Model(data["P"], data["Q"], data["Y"], data["V0sq"], None, 1.96)
    true = f.truth()[0]
    leaves = f.truth_leaves() if load else true
    src = f.source_lines() if f.hidden else []
    u = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])
    row = dict(feeder=feeder_dict(f), load_modelled=load, share=load_share(data["P"], u),
               true_path=[list(g) for g in src])
    if load:
        places = place_costs(model, true)
        where = str(src[0]) if src else "None"
        row["true_place_gap"] = next((g for g, D, _ in places if D == where), None)
        row["best_place"] = places[0][1]
    for name, m, t in (("modelled", model, leaves), ("ignored", plain, true)):
        h = score(m, t)
        row[name] = dict(h_true=h, evidence=[score(m, [C for C in t if tuple(i for i in C if i < f.n) != rl])-h
                                             for rl in f.root_lines()])
    return row


def hidden_check(args):
    rows = []
    for f in hidden_instances(args.seeds, args.layouts or HIDDEN_LAYOUTS, args.per_seed, args.pool):
        r = hidden_check_one(f)
        rows.append(r)
        print(f"{f.name}: share {100*r['share']:.2f}% load {r['load_modelled']}; place gap {r.get('true_place_gap')} "
              f"best {r.get('best_place')}; cabinet evidence modelled {[round(x, 1) for x in r['modelled']['evidence']]}"
              f", ignored {[round(x, 1) for x in r['ignored']['evidence']]}", flush=True)
    if args.out != str(OUT):
        for r in rows:
            write_row(Path(args.out), r)


def hidden_summary(args):
    """E8's tables: the source twins by arm (cabinet cables, accuracy, the source's place) and by place; the twins
    without a source (the gate's false alarms)."""
    rows = read_rows(Path(args.out))
    src = [r for r in rows if r["feeder"].get("hidden")]
    ctl = [r for r in rows if not r["feeder"].get("hidden")]
    names = {"B": "basic, source modelled", "D": "proposed, source modelled", "B0": "basic, PCC ignored",
             "D0": "proposed, PCC ignored", "S": "revised (S), source modelled", "S2": "revised (S2), source modelled"}
    arms = [a for a in names if any(a in r["arms"] for r in src)]
    certifying = lambda a: a.startswith("D") or a in ("S", "S2")       # the arms with Algorithm 1's certificate
    print(f"{len(src)} twins with a source, {len(ctl)} without\n")
    print("| arm | cabinet cables found | certified | mean F1 | meters with the right path | decided wrong | "
          "source path right | true place within 4.6 | place decided |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for a in arms:
        A = [(r, r["arms"][a]) for r in src if a in r["arms"]]
        found = sum(sum(x["found"]) for _, x in A)
        total = sum(len(x["found"]) for _, x in A)
        cert = sum(sum(x.get("certified", [])) for _, x in A) if certifying(a) else "-"
        paths = [right_paths(x["tree"], case_of(r["feeder"])) for r, x in A]
        s = [x["source"] for _, x in A if "source" in x]
        right = f"{sum(y['path_right'] for y in s)}/{len(A)}" if s else "-"
        near = f"{sum(y['place_gap'] is not None and y['place_gap'] <= 4.6 for y in s)}/{len(A)}" if s else "-"
        decided = f"{sum(y['decided'] for y in s)}/{len(A)}" if s and all("decided" in y for y in s) else "-"
        print(f"| {names[a]} | {found}/{total} | {cert} | {np.mean([x['f1'] for _, x in A]):.3f} | "
              f"{100*sum(p[0] for p in paths)/sum(p[1] for p in paths):.0f}% | "
              f"{sum(x['decided_wrong'] for _, x in A)} | {right} | {near} | {decided} |")
    p = next((a for a in ("S", "S2", "D") if a in arms), None)        # the proposed arm of the by-place table
    if p is not None:
        print(f"\n| place | share | twins | found: {' / '.join(arms)} | {p} certified | {p} source path right | "
              f"{p} place decided |")
        print("| --- | ---: | ---: | --- | ---: | ---: | ---: |")
        for place in HIDDEN_PLACES:
            for share in HIDDEN_SHARES:
                g = [r for r in src if r["feeder"]["hidden"][0] == place and abs(r["feeder"]["hidden"][1]-share) < 1e-9]
                X = [r["arms"][p] for r in g if p in r["arms"]]
                if not X:
                    continue
                f = lambda a: str(sum(sum(r["arms"][a]["found"]) for r in g if a in r["arms"])) \
                    if any(a in r["arms"] for r in g) else "-"
                print(f"| {place} | {share:.0%} | {len(g)} | {' / '.join(f(a) for a in arms)} of "
                      f"{sum(len(x['found']) for x in X)} | {sum(sum(x.get('certified', [])) for x in X)} | "
                      f"{sum(x.get('source', {}).get('path_right', False) for x in X)} | "
                      f"{sum(bool(x.get('source', {}).get('decided')) for x in X)} |")
    if not ctl:
        print("\nNo twins without a source here (run with --no-controls): N11's rows of the same evaluations serve.")
    if ctl:
        alarms = sum(r["load_modelled"] for r in ctl)
        print(f"\nTwins without a source: the gate modelled a load in {alarms} of {len(ctl)} (false alarms); "
              f"cabinet cables found B {sum(sum(r['arms']['B']['found']) for r in ctl if 'B' in r['arms'])}, "
              f"D {sum(sum(r['arms']['D']['found']) for r in ctl if 'D' in r['arms'])} of "
              f"{sum(len(r['arms']['D']['found']) for r in ctl if 'D' in r['arms'])}")


# ------------------------------------------------------------------ scan: true evidence and the builders' trees
def scan_one(f):
    from ptid.method.builders import NAMES, builder_trees
    from ptid.runs.node_study import Simulator, model_of, score
    data = Simulator(f).history()
    model, _ = model_of(data)
    true, flat, _ = f.truth()
    h = score(model, true)
    ev = {C: score(model, [D for D in true if D != C])-h for C in true}
    trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)
    rl = f.root_lines()
    return dict(feeder=f.name, label=f.label, n=f.n, width=len(f.kids),
                roots=[dict(size=len(C), evidence=ev[C], pool=sum(C in t for t in trees),
                            volt_m=C in trees[NAMES.index("volt_m")]) for C in rl],
                others=sorted(ev[C] for C in ev if C not in rl), mean_kw=float(data["P"].mean()*BASE_KW))


def scan(args):
    fs = list(instances(args.seeds, args.widths or WIDTHS, args.r_levels or (MAIN_R if args.layouts else R_LEVELS), loads=args.loads,
                        pool=args.pool, cabinets=args.cabinets, layouts=args.layouts, kinds=args.kinds, per_seed=args.per_seed))
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(scan_one, fs):
            low = sum(e < 4.6 for e in row["others"])
            print(f"{row['feeder']}: {row['n']} meters, {row['mean_kw']:.2f} kW per meter; " + " | ".join(
                f"root {x['size']}m ev {x['evidence']:.1f} pool {x['pool']}/9 volt_m {int(x['volt_m'])}"
                for x in row["roots"]) + f"; other lines {len(row['others'])}, min ev "
                f"{min(row['others']) if row['others'] else float('nan'):.1f}, below 4.6: {low}", flush=True)


# ------------------------------------------------------------------ check: which search finds the root lines
def check_one(f, seconds=60., gamma=.5):
    """From the true children (the root lines removed): node refinement by the node MIQP (N5's price_loop) and by
    the greedy union search (N5's local_loop), same price; plus the true evidence and the nine builders' trees."""
    import time
    from ptid.method.builders import NAMES, builder_trees
    from ptid.runs.node_study import Simulator, local_loop, model_of, price_loop, score
    data = Simulator(f).history()
    model, _ = model_of(data)
    true, flat, _ = f.truth()
    h = score(model, true)
    trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)
    t0 = time.perf_counter()
    miqp, _, _ = price_loop(model, flat, seconds, gamma=gamma)
    t1 = time.perf_counter()
    greedy, _, _ = local_loop(model, flat, gamma=gamma)
    t2 = time.perf_counter()
    warm = warm_loop(model, flat, seconds, gamma)
    t3 = time.perf_counter()
    return dict(feeder=f.name, label=f.label, n=f.n, width=len(f.kids),
                roots=[dict(size=len(rl), evidence=score(model, [C for C in true if C != rl])-h,
                            pool=sum(rl in t for t in trees), volt_m=rl in trees[NAMES.index("volt_m")],
                            miqp=rl in set(miqp), greedy=rl in set(greedy), warm=rl in set(warm))
                       for rl in f.root_lines()],
                extra_miqp=len(set(miqp)-set(true)), extra_greedy=len(set(greedy)-set(true)),
                extra_warm=len(set(warm)-set(true)), seconds_miqp=t1-t0, seconds_greedy=t2-t1, seconds_warm=t3-t2,
                node_seconds=seconds)


def warm_loop(model, tree, seconds, gamma, K=9, max_add=10):
    """N5's price_loop with each node MIQP warm-started from the greedy union (search.best_addition, node_warm)."""
    from ptid.method.search import best_addition
    tree = list(canonical(tree))
    for _ in range(max_add):
        best, _ = best_addition(model, tree, K, seconds, node_gamma=gamma, node_warm=True)
        if best is None:
            break
        tree.append(tuple(best))
    return canonical(tree)


def check(args):
    out = Path(args.check_out)
    done = {r["feeder"] for r in read_rows(out)}
    todo = [f for mix in args.mixes for f in instances(args.seeds, args.widths or WIDTHS, mix=mix, controls=False,
                                                         excitation=args.excitation) if f.name not in done]
    print(f"{len(todo)} feeders to check ({len(done)} done) -> {out}", flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = {pool.submit(check_one, f): f for f in todo}
        for job in as_completed(jobs):
            row = finished(job, jobs[job], "check", out)
            if row is None:
                continue
            write_row(out, row)
            log_line(lambda: f"{row['feeder']}: " + " | ".join(
                f"{x['size']}m ev {x['evidence']:.1f} pool {x['pool']} miqp {int(x['miqp'])} greedy {int(x['greedy'])} "
                f"warm {int(x['warm'])}" for x in row["roots"]) + f"; extra {row['extra_miqp']}/{row['extra_greedy']}/"
                f"{row['extra_warm']}; {row['seconds_miqp']:.0f}s/{row['seconds_greedy']:.0f}s/"
                f"{row['seconds_warm']:.0f}s")
    rows = read_rows(out)
    print("\n| mix | excitation | width | MIQP limit s | root lines | evidence (median) | best builder | node MIQP | "
          "greedy | MIQP warm | MIQP only | greedy only | warm only (vs greedy) |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    groups = {}
    for r in rows:
        mix = r["label"].split("_")[0] if not r["label"].startswith("w") else "base"
        exc = r["label"].split("_e")[-1] if "_e" in r["label"] else "0.32"
        key = (mix, exc, r["width"], r.get("node_seconds", 30.))
        groups.setdefault(key, []).extend(x for x in r["roots"] if x["evidence"] > 0)
    for (mix, exc, w, sec), xs in sorted(groups.items()):
        warm = [x.get("warm") for x in xs]
        print(f"| {mix} | {exc} | {w} | {sec:.0f} | {len(xs)} | {np.median([x['evidence'] for x in xs]):.1f} | "
              f"{sum(x['volt_m'] for x in xs)} | {sum(x['miqp'] for x in xs)} | {sum(x['greedy'] for x in xs)} | "
              f"{sum(w for w in warm if w) if None not in warm else '-'} | "
              f"{sum(x['miqp'] and not x['greedy'] for x in xs)} | {sum(x['greedy'] and not x['miqp'] for x in xs)} | "
              f"{sum(bool(x.get('warm')) and not x['greedy'] for x in xs) if None not in warm else '-'} |")


# ------------------------------------------------------------------ show: the feeders and the true evidence
def evidence(f):
    """H(true tree without the line) - H(true tree), per true line: the most any method could see."""
    from ptid.runs.node_study import Simulator, model_of, score
    model, _ = model_of(Simulator(f).history())
    true, _, _ = f.truth()
    h = score(model, true)
    return {C: score(model, [D for D in true if D != C])-h for C in true}


def show(args):
    for f in instances(args.seeds):
        ev = evidence(f)
        roots = f.root_lines()
        kids = " ".join("".join(map(str, k)) for k in f.kids)
        print(f"{f.name}: {f.n} meters, children {kids}")
        for rl in roots:
            print(f"   root line of {len(rl)} meters ({len(rl)/f.n:.0%}): evidence {ev[rl]:.1f}")
        rest = sorted((ev[C], len(C)) for C in ev if C not in roots)
        print(f"   other lines {len(rest)}: evidence min {rest[0][0]:.1f}, below 4.6: "
              f"{sum(e < 4.6 for e, _ in rest)}" if rest else "   no other lines")


# ------------------------------------------------------------------ run: three arms end to end
def limits(name):
    """Solver limits: 'short' (node_pipeline.SHORT, every N test so far), 'mid' (60 s per tree and node solve, 30 s
    per flip test) or 'full' (the protocol's: identify.Settings defaults)."""
    from dataclasses import replace
    from ptid.runs.node_pipeline import FULL, SHORT
    return {"short": SHORT, "full": FULL,
            "mid": replace(SHORT, short_seconds=60, long_seconds=60, flip_seconds=30, node_seconds=60,
                           start_seconds=5)}[name]


BASELINES = ("B", "L", "SB")         # baselines: never the proposed arm that a probing ladder runs inside its days
ABLATION_BASE = "X240"               # E2's ablations take one part off this arm (EXPERIMENTS.md). "S" until
# 2026-12-03, when X240 was confirmed on all 16 seed-81 cases (x240_81.jsonl: equal to S on 15, better on M2p_1)


def arm_settings(st):
    """B: Algorithm 1 without the node MIQP (wide nodes skipped); L: a greedy union search at wide nodes in its place
    (search.greedy_union), same price; D: the method (node MIQP at wide nodes, warm-started from the greedy union,
    gamma 0.5). All with the line swap."""
    from dataclasses import replace
    B = replace(st, wide_node_miqp=False, node_swap=True)
    D = replace(st, node_gamma=.5, node_swap=True, node_warm=True)
    arms = {"B": B, "L": replace(st, wide_node_greedy=True, node_gamma=.5, node_swap=True), "D": D,
            "B0": B, "D0": D,     # E8: B and D with the PCC ignored (one() passes no PCC power)
            "N": replace(D, labels=False),                          # D without labels and anchors (2026-12-02)
            "P": replace(D, first_extra=9.2, vote_credit=9.2/9),   # D with the first solve's price: +2m less 2m/9
            # per builder vote, so a line all nine builders hold pays the usual price and a one-vote line 8.2 more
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
                          select_loop=True, loop_prune=True),
            # SB (2026-12-02, the fair basic): S without the node MIQP. Nodes wider than K children are skipped in line
            # generation and the swaps, the end steps are the polish (no root swap: it is a node MIQP), prune and the
            # decided step, and there is no certificate (its node flip test is a node MIQP). B is the basic of the
            # earlier Algorithm 1 (labels, 2 rounds, only the decided step at the end).
            "SB": replace(D, labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True,
                          select_loop=True, wide_node_miqp=False),
            # SP (2026-12-02, candidate): S whose line generation at wide nodes also solves for two sibling lines at
            # once (Settings.node_pairs): M2p_1's two side-by-side cabinets pay more together than apart
            "SP": replace(D, labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True,
                          select_loop=True, node_pairs=True)}
    # X240 (2026-12-03, the proposed version): S with 240 s per node MIQP. Defined here so it can be the ablation base;
    # the same settings as the X240 that took one part (the time limit) off S before.
    arms["X240"] = replace(arms["S"], node_seconds=240.)
    # E2 (EXPERIMENTS.md): one part of the ablation base off at a time. XG is a labelled ablation (what the node MIQP's
    # exactness adds), never a baseline; SB (above) is the basic, the node MIQP off.
    X = arms[ABLATION_BASE]
    arms.update({"XG": replace(X, wide_node_greedy=True, node_pairs=False),   # a greedy union search at wide nodes
                 "XP": replace(X, node_pairs=not X.node_pairs),              # the pair search flipped
                 "X1": replace(X, first_votes=1), "X4": replace(X, first_votes=4),     # the vote pool: 1 or 4 votes
                 "XF": replace(X, first_seconds=.01),          # the first tree from the local search only (no MIQP)
                 "XN": replace(X, select=False),               # no selection after line generation
                 "XW": replace(X, node_swap=False),            # no swaps
                 "XE": replace(X, end_steps=False),            # no end steps (root swap, polish, prune)
                 "XD": replace(X, decided_step=False),         # no decided step
                 "X0": replace(X, node_gamma=0.),              # no wide-node price
                 # XS (2026-12-11, phase K; the user: "Yes, set the rule"): the simpler candidate, X0 and XD together
                 "XS": replace(X, node_gamma=0., decided_step=False),
                 # XSF (2026-12-11, phase L; the user: "Test the XS, and check the Phase K's setting"): XS kept the price
                 # in prune (main_cases.prune's fixed gamma 0.5) and the probing day's decided step and attached
                 # questions (node_probe2.DECIDED); XSF has neither part anywhere: no wide-node price in line
                 # generation, pair swap and prune, no decided step in Algorithm 1 or at a probing day's end
                 "XSF": replace(X, node_gamma=0., prune_gamma=0., decided_step=False),
                 # X0F (2026-12-11, phase M, the 2 x 2 ablation with X240, XD and XSF): the wide-node price off
                 # everywhere (line generation, pair swap, prune), the decided step and attached questions kept. XD
                 # above is the other one-part arm: on this branch its probing day follows decided_step too
                 "X0F": replace(X, node_gamma=0., prune_gamma=0.),
                 "X15": replace(X, node_seconds=15.),          # node MIQP limit (60 s is S)
                 "X2": replace(X, loop_prune=True),            # the polish and prune inside every pass
                 # the user (2026-12-03): give every node MIQP time to converge. Gurobi stops when it proves the optimum,
                 # so the 1 h limit binds only at the hard nodes; the certificate's flip test gets the same limit. XC4:
                 # the same with 4 threads per solve (for a few evaluations at a time)
                 "XC": replace(X, node_seconds=3600., cert_seconds=3600.),
                 "XC4": replace(X, node_seconds=3600., cert_seconds=3600., node_threads=4),
                 # the user (2026-12-03): XC with the pair swap (one line out, up to two in, when a pass changes nothing)
                 "XCP": replace(X, node_seconds=3600., cert_seconds=3600., pair_swap=True)})
    # Phase N (2026-12-13, the third freeze's Table IV; the user: "Yes, approve plan"): E2's five other parts off from
    # XD, the proposed version of the third freeze: XG, X1, XN, XW and XE each with the decided step off. The decided
    # step added to XD is X240
    XD = arms["XD"]
    arms.update({"XDG": replace(XD, wide_node_greedy=True, node_pairs=False), "XD1": replace(XD, first_votes=1),
                 "XDN": replace(XD, select=False), "XDW": replace(XD, node_swap=False),
                 "XDE": replace(XD, end_steps=False),
                 # the user (2026-12-13, phase N): "make sure each ablation disables exactly the intended component".
                 # XDP: the wide-node price off everywhere (line generation, pair swap, prune and the root swap's added
                 # line). XSF kept the root swap's price (node_ladder.GAMMA, fixed until 2026-12-13), so it is XDP
                 # less root_gamma = 0
                 "XDP": replace(XD, node_gamma=0., prune_gamma=0., root_gamma=0.),
                 # SBD (development only; the user: "add SB without the decided step as a development-only control to
                 # isolate the contribution of the node MIQP; keep the registered SB comparison unchanged"): SB with
                 # the decided step off. Against XD it differs in the node MIQP alone (line generation and swaps skip
                 # wide nodes, no root swap, no certificate); node_seconds (60 s in SB, 240 s in XD) is read only by
                 # node MIQPs, so it changes nothing here
                 "SBD": replace(arms["SB"], decided_step=False)})
    # Phase O (2026-12-14, the user: "investigate whether XD can be simplified further ... Keep XD frozen as the
    # reference"): XD with end steps or pass swaps off. The user's variants R, P, A, B, C are the arms VR, VP, VA, VB, VC
    # (P and N are names of older arms that main_cases.one prunes by name). Each removes its steps where a NEW tree is
    # finished (after the search, in main_cases.one, a rung's start and a probing day's end); the previous leader is
    # refined at a probing day's end as in XD. The arm with "L" appended also removes them from that refinement of the
    # PREVIOUS LEADER. Nothing but a probing day's end has a previous leader, so V and VL agree everywhere else. VWR
    # completes the 2 x 2 x 2 of pass swaps x root swap x prune (XD, VR, VP, VA, XDW, VWR, VB, VC); VNR with XDN, VR
    # and XD is the 2 x 2 of selection x root swap.
    off = dict(R=dict(root_swap=False), P=dict(end_prune=False), A=dict(root_swap=False, end_prune=False),
               B=dict(node_swap=False, end_prune=False), C=dict(node_swap=False, root_swap=False, end_prune=False),
               WR=dict(node_swap=False, root_swap=False), NR=dict(select=False, root_swap=False))
    for v, kw in off.items():
        prev = dict(prev_root_swap=kw.get("root_swap", True), prev_prune=kw.get("end_prune", True))
        arms["V"+v] = replace(XD, **kw)
        arms["V"+v+"L"] = replace(XD, **kw, **prev)
    # Phase O follow-up (2026-12-15, the user: "Test leader step first"): VAS is VA with the previous leader refined by
    # the root swap and the polish alone (its prune off; VAL also turns the root swap off). It differs from VA only at
    # a probing day's end, so it runs only at x + 1, from VA's starts (day_replay --arm VAS)
    arms["VAS"] = replace(arms["VA"], prev_prune=False)
    # Phase P (2026-12-15, the user: "Yes, go with VAS"): the ablation of VAS, the fourth freeze's candidate. Each arm is
    # phase N's ablation arm with VAS's end steps (a new tree: the polish alone; the previous leader: the root swap and
    # the polish), so it shares that arm's search (identify.END_ONLY) and differs from VAS in its one part alone:
    # VASG the greedy union at wide nodes (a labelled baseline), VAS1 the vote pool off, VASN no re-selection, VASP no
    # wide-node price anywhere, VASB no node MIQP at all (SB's search). At x + 0 VAS without the polish is XDE (end_steps
    # off skips every end step) and VAS without pass swaps is VC (phase O), so they get no new arm
    vas_end = dict(root_swap=False, end_prune=False, prev_prune=False)
    arms.update({"VASG": replace(arms["XDG"], **vas_end), "VAS1": replace(arms["XD1"], **vas_end),
                 "VASN": replace(arms["XDN"], **vas_end), "VASP": replace(arms["XDP"], **vas_end),
                 "VASB": replace(arms["SBD"], **vas_end)})
    # Phase P, the day-end rule (2026-12-16, the user: "Use B (margin 0)"; phaseP/DAY_END_RULES_s8186.md): VAL0 is VAL
    # (no root swap and no prune for a new tree or the previous leader; the leader's polish at m) whose day end keeps
    # the leader only when the new tree's H is not lower (margin 0): rule B, the lower-H tree of the leader and the new
    # tree. It differs from VAS only at a probing day's end (prev_root_swap, prev_margin), so it shares VAS's search
    # and VA's starts
    arms["VAL0"] = replace(arms["VAL"], prev_margin=False)
    # Phase R (2026-12-16, the user): VAL0 with the polish inside Algorithm 1's loop, after the swaps and before the
    # stability check, and no polish after the loop; everything else VAL0's (no prune, no root swap)
    arms["VLP"] = replace(arms["VAL0"], loop_polish=True, end_polish=False)
    # Phase S's arm D at x + 0 (one start: no probing leader exists) = S0's C: VLP's loop with the re-selection in every
    # pass (the P2 study's common framework, 2026-12-17; leader_fixed.job_dual's st[True])
    arms["VLPE"] = replace(arms["VLP"], reselect_every=True)
    # W0-W2 (2026-12-17, the user: node-level complexity regularisation on top of D): D's loop at x + 0 (VLPE) with the
    # node price nowhere (W0), at nodes of more than K children (W1 = VLPE, the method), or at every node of 3 or more
    # children (W2: Settings.node_price_from); gamma 0.5 and the enumeration / node-MIQP cutoff K = 9 in all three
    arms["W1"] = arms["VLPE"]
    arms["W0"] = replace(arms["VLPE"], node_gamma=0.)
    arms["W2"] = replace(arms["VLPE"], node_price_from=3)
    # WG and WS (2026-12-18, the user: "test whether moving the node-price penalty from candidate generation to
    # Re-selection improves the balance between structural discovery and false-line suppression"; registered c857b2e):
    # W2's price (gamma 0.5 at every node of 3 or more children) charged in the Re-selection on the lines it newly
    # selects, line generation by W0's rule; the width at generation (WG) or in the pass-start tree (WS)
    arms["WG"] = replace(arms["W2"], select_price="gen")
    # WGT (2026-12-19, the user: "Just use WG, but give solver more time"): WG with 3600 s per node MIQP and for the
    # first tree's MIQP (XC's node limit); Gurobi stops when it proves, so the limit binds only on hard solves. For the
    # x + 0 searches and the day-end DUAL (leader_fixed --dual-limits WGT); the hourly probing loop keeps WG's limits
    arms["WGT"] = replace(arms["WG"], node_seconds=3600., first_seconds=3600.)
    arms["WS"] = replace(arms["W2"], select_price="start")
    # E2 (P0, 2026-12-18; EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0", D5 and the orchestrator's
    # decision 3): one component off from WG or W0, every dependent end step as theirs. WGB: WG with no node MIQP at
    # nodes of more than K = 9 children (line generation and the swaps skip them; the enumeration up to K stays) and
    # end_steps off, because one()'s branch for arms without the wide-node MIQP polishes at 1e-3 (SB's end) while WG's
    # end steps are all off (finish with no root swap and the polish at margin inf: canonical order only); WGB keeps
    # WG's certificate (certified_arm: a priced Re-selection). W0N: W0 with no Re-selection (identify.price:
    # Settings.select, the only reader)
    arms["WGB"] = replace(arms["WG"], wide_node_miqp=False, end_steps=False)
    arms["W0N"] = replace(arms["W0"], select=False)
    # PROP's ablations (2026-12-19; PROP = WGT, the user's name for the method; the user: "We should do ablation as fast
    # as possible, to check the method"): E2's removals with PROP's limits (3600 s per node MIQP and for the first
    # tree's MIQP), so each differs from PROP in its component alone. W0T: no node price (W0); W0NT: no node price and
    # no Re-selection (W0N); WGBT: no node MIQP at nodes of more than K children, end_steps as WGB's (WGB)
    for k in ("W0", "W0N", "WGB"):
        arms[k+"T"] = replace(arms[k], node_seconds=arms["WGT"].node_seconds, first_seconds=arms["WGT"].first_seconds)
    return arms


def certified_arm(name, st):
    """Whether main_cases.one gives arm `name` (settings st) Algorithm 1's certificate: the D arms and the revised
    Algorithm 1 with the wide-node MIQP (the gate until 2026-12-18, unchanged for every earlier arm), and, since P0's E2
    (decision 3), the revised Algorithm 1 with a priced Re-selection (select_price: WG's family). Every earlier arm with
    a select_price (WG, WS) has the wide-node MIQP, so every earlier arm is certified as before; WGB (WG without the
    wide-node MIQP) keeps WG's certificate, and so does a copy of it under another name (a repeated control). The
    certificate's node flip test evaluates the found tree; it is not part of the arm's search."""
    return name.startswith("D") or (st.select_loop and (st.wide_node_miqp or bool(st.select_price)))


def own_first(st):
    """An arm whose first solve differs from D's (its own price, pool or limit) does not share D's."""
    return bool(st.first_extra or st.first_votes > 1 or st.first_seconds)


def one(f, limit="short", label_seconds=60., arms=("B", "D")):
    """N8's per-feeder code (node_roots_e2e.one) with the greedy arm L added, and N10's certificate (the node flip
    test and the one-meter check) for D's root lines and for its extra lines over half the meters."""
    import time
    from ptid.method.builders import NAMES, builder_trees
    from ptid.method.identify import identify, pass_log
    from ptid.method.labels import grouping
    from ptid.method.model import Model
    from ptid.runs.node_probe2 import certify
    from ptid.runs.node_study import Simulator, code_version, feeder_dict, grouping_f1, model_of, score
    t0 = time.perf_counter()
    data = Simulator(f).history()
    true, flat, _ = f.truth()
    roots = f.root_lines()
    model, load = model_of(data)
    trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)
    pool = {C for t in trees for C in t}
    h_true = score(model, true)
    row = dict(feeder=feeder_dict(f), code=code_version(),     # the commit and p_s (F3, 2026-12-04): the setting
               p_s=dict(setting=model_module.P_S, used=model.p_s),  # (None: the measured rule) and the value used
               penalty=dict(kind=model.penalty, eta=model.eta, beta=model.beta, N=model.N,      # the P2 study
                            eta_hours=model_module.ETA_HOURS),
               load_modelled=load, limits=limit,
               roots=[dict(line=list(rl), share=len(rl)/f.n, evidence=score(model, [C for C in true if C != rl])-h_true,
                           in_pool=rl in pool, builders=[n for n, t in zip(NAMES, trees) if rl in t]) for rl in roots],
               builder_f1={n: grouping_f1(t, true) for n, t in zip(NAMES, trees)},
               builder_extra={n: len(set(t)-set(true)) for n, t in zip(NAMES, trees)},
               builder_trees={n: [list(C) for C in t] for n, t in zip(NAMES, trees)}, arms={})
    if load:                                   # E8: the root lines' evidence over the leaves with the source
        leaves = f.truth_leaves() if hasattr(f, "truth_leaves") else true
        h_leaves = score(model, leaves)
        for x, rl in zip(row["roots"], roots):
            x["evidence"] = score(model, [C for C in leaves if grouping(C, f.n) != rl])-h_leaves
        if getattr(f, "hidden", ()):
            src = f.source_lines()
            row["source"] = dict(true_path=[list(g) for g in src], true_place=str(src[0]) if src else "None")
    firsts = {}
    searches = {}                              # phase O: arms that differ in identify.END_ONLY alone share one search
    import copy
    from dataclasses import asdict
    from ptid.method import search, solvelog
    from ptid.method.identify import END_ONLY
    for name, st in arm_settings(limits(limit)).items():
        if name not in arms:
            continue
        s0 = time.perf_counter()
        search.SOLVES.clear()                  # this arm's node MIQPs (children, seconds, status, gap) for its row
        solvelog.LOG.clear()                   # phase N: every MIQP of the arm with its step (solve_log in the row)
        solvelog.STAGE[:] = ["other", None]
        search.THREADS = st.node_threads
        blind = name.endswith("0") and name in ("B0", "D0")    # E8: the PCC ignored (X0 is an ablation, not blind)
        m = Model(data["P"], data["Q"], data["Y"], data["V0sq"], None, 1.96) if blind else model
        key = (blind, tuple((k, v) for k, v in sorted(asdict(st).items()) if k not in END_ONLY))
        shared = None
        if key in searches:                    # the same search as an earlier arm of this row: its output, solves and
            shared, out0, secs, log0, solves0 = searches[key]      # seconds (the arm's seconds include them)
            out = copy.deepcopy(out0)
            solvelog.LOG[:] = [dict(x) for x in log0]
            search.SOLVES[:] = list(solves0)
            s0 = time.perf_counter()-secs
        else:
            out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], *((None, None) if blind else
                           (data["Ppcc"], data["Qpcc"])), st, paired_first=None if own_first(st) else firsts.get(blind))
            searches[key] = (name, copy.deepcopy(out), time.perf_counter()-s0, [dict(x) for x in solvelog.LOG],
                             list(search.SOLVES))
        if blind not in firsts and not own_first(st):        # P's and S's first solves are their own: not shared
            firsts[blind] = out["first"]
            if not blind:
                row["roots_in_first"] = [rl in set(map(tuple, out["first"]["tree"])) for rl in roots]
        with_source = m.leaves > f.n
        lines = [tuple(C) for C in out["lines"]] if with_source else [tuple(g) for g in out["tree"]]
        pruned, undecided = [], []
        revised = st.select_loop               # the revised Algorithm 1 (S and its variants): its end steps
        ends = revised and st.end_steps        # (ALGORITHM1_REVISED.md 4.1), as probing's refit runs them: root swap,
        t_end = time.perf_counter()
        meters = lambda T: [list(g) for g in canonical(g for g in (grouping(tuple(C), f.n) for C in T) if g)]
        trace = dict(before_end=meters(lines))  # phase N (logging only): the tree after each step, as meter groupings
        if ends and st.wide_node_miqp:         # polish (leaf moves, so with the unmetered load too, since 2026-12-02)
            from ptid.runs import node_probe2
            with solvelog.stage("root_swap"):  # the root swap: its node MIQP limit and price
                lines, moves = node_probe2.finish(m, lines, st.node_seconds, node_probe2.end_margin(st),
                                                  gamma=st.root_gamma,
                                                  **node_probe2.off_root(st.root_swap))     # phase O: VR, VA, VC, VWR, VNR skip it
            lines = [tuple(C) for C in lines]  # (the root swap's and prune's lines are over the model's leaves)
            trace.update(root_swap=dict(node_probe2.LAST_FINISH), polish=moves, after_end=meters(lines))
        elif ends:                             # SB, the fair basic: the polish without the root swap (its node MIQP)
            from ptid.runs.node_probe2 import polish
            lines, moves = polish(m, canonical(lines), m.n)
            lines = [tuple(C) for C in lines]
            trace.update(root_swap=None, polish=moves, after_end=meters(lines))
        t_prune = time.perf_counter()
        if (name in ("D", "D0", "L", "P", "N") or ends) and PRUNE and st.end_prune:    # L: the greedy arm ends as D does (only the wide-node search differs); phase O: VP, VA, VB, VC skip it
            pruning = []
            lines, pruned = prune(m, lines, gamma=st.prune_gamma, trace=pruning)   # XSF (2026-12-11): the arm's price in prune
            trace.update(prune=pruning, after_prune=meters(lines))
        if DECIDED and st.decided_step and (revised or not with_source):    # basic and proposed alike: the lines decided at m (with a load:
            # the revised Algorithm 1 only; the earlier arms keep their E8 rows)
            from ptid.runs.node_probe2 import decided
            lines, undecided = decided(m, lines)
        t_done = time.perf_counter()
        tree = canonical(g for g in (grouping(C, f.n) for C in lines) if g) if with_source else lines
        support = {}                           # meter grouping -> its line (with the source when it is below)
        for C in sorted(lines, key=len):
            if grouping(C, f.n):
                support[grouping(C, f.n)] = C
        labels = {tuple(x["grouping"]): x["label"] for x in out["labels"]}
        rounds = [x for x in out["rounds"] if "price" in x]
        wide = [w for x in rounds for s in x["price"].get("scans", [x["price"]]) for w in s.get("wide_nodes", [])]
        swaps = [s for x in rounds for s in x.get("swap", {}).get("swaps", [])]
        found = [rl in set(tree) for rl in roots]
        arm = dict(tree=[list(C) for C in tree], f1=grouping_f1(tree, true), extra=[list(C) for C in set(tree)-set(true)],
                   found=found, labels=[labels.get(rl) for rl in roots],
                   decided_wrong=sum(labels.get(C) == "decided" for C in set(tree)-set(true)),
                   wide_searches=dict(miqp=sum(w["status"] not in ("skipped", "greedy") for w in wide),
                                      greedy=sum(w["status"] == "greedy" for w in wide),
                                      skipped=sum(w["status"] == "skipped" for w in wide)),
                   swaps=swaps, swapped_in=[any(grouping(tuple(s["new"]), f.n) == rl for s in swaps) for rl in roots],
                   stop=out["stop"], seconds=time.perf_counter()-s0, pruned=[list(C) for C in pruned],
                   undecided=[dict(line=list(C), rise=round(r, 2)) for C, r in undecided])
        if revised:                            # the passes' trace (2026-12-02): lines added (pairs among them), swaps
            arm["passes"] = [dict(added=[list(C) for C in x["price"].get("added", [])],
                                  swaps=len(x.get("swap", {}).get("swaps", [])),
                                  polish=x.get("polish"), polish_gain=x.get("polish_gain"),   # phase R (VLP)
                                  seconds=round(x.get("search_seconds", 0.), 1),
                                  pair_swap=(x.get("pair_swap") or {}).get("swap"),
                                  times={k: round(v, 1) for k, v in x.get("times", {}).items()},
                                  log=pass_log(x))                 # W0-W2 (logging only)
                            for x in out["rounds"] if "trees" in x]
        t_cert = time.perf_counter()
        if certified_arm(name, st):            # the proposed arms (and E2's WGB): Algorithm 1's certificate
            cs = st.cert_seconds or label_seconds    # the node flip test's limit (Settings.cert_seconds)
            with solvelog.stage("certificate"):      # phase N: its solves apart from the topology search's
                cert = [certify(m, lines, support[rl], f.n, cs) if ok else None
                        for rl, ok in zip(roots, found)]
                arm["node_labels"] = [c and c["node"] for c in cert]
                arm["certified"] = [bool(c and c["decided"]) for c in cert]
                arm["cert_gaps"] = [c and dict(node=c["node_gap"], meter=c["meter_gap"]) for c in cert]   # m offline
                big = [C for C in set(tree)-set(true) if len(C) > f.n/2]
                arm["extra_decided"] = sum(certify(m, lines, support[C], f.n, cs)["decided"] for C in big)
        if with_source:                        # E8: where the method put the source
            arm["gate"] = out["gate"]
            src = source_report(m, lines, tree, out, revised)
            arm["source"] = dict(src, places=src["places"][:6])
            if "source" in row:
                gaps = {D: g for g, D in src["places"]}
                arm["source"].update(path_right=sorted(map(tuple, src["path"])) ==
                                     sorted(map(tuple, row["source"]["true_path"])),
                                     place_gap=gaps.get(row["source"]["true_place"]))
        elif not blind and "gate" in out:
            arm["gate"] = out["gate"]
        arm["node_solves"] = [list(x) for x in search.SOLVES]   # (children, seconds, status, gap) of each node MIQP
        if revised:                            # phase N (logging only): the search's own record, step by step
            half = m.N/2
            H = lambda x: None if x is None else round(float(x)*half, 4)
            fst = out["first"]
            pool_g = {grouping(tuple(C), f.n) for C in fst["domain"]["lines"]}-{None}
            sel = lambda s: None if not s or s.get("status") is None else dict(
                status=s["status"], crit=H(s.get("crit")), bound=H(s.get("bound")), closed=s.get("gap_closed"),
                pool=s.get("pool"), seconds=round(s.get("seconds", s.get("miqp_seconds", 0.)), 1),
                **({"penalised": True} if s.get("penalised") else {}))   # WG, WS: crit and bound include prices
            trace.update(pool=len(fst["domain"]["lines"]), true_lines=len(true),
                         true_in_pool=sum(C in pool_g for C in true), roots_in_pool=[rl in pool_g for rl in roots],
                         first=dict(sel(fst), tree=meters(fst["tree"]), warm=H(fst.get("warm_crit")),
                                    solver=H(fst.get("solver_crit"))),
                         passes=[dict(start=meters(x["trees"].get("start", [])), price=meters(x["trees"]["price"]),
                                      swap=meters(x["trees"].get("swap", x["trees"]["price"])), reselect=sel(x["solve"]))
                                 for x in out["rounds"] if "trees" in x])
            arm["wide_nodes"] = [dict(pass_=x.get("round"), children=w["children"], status=w["status"],
                                      gain=None if w.get("gain_h") is None else round(float(w["gain_h"]), 3),
                                      price=None if w.get("price_h") is None else round(float(w["price_h"]), 3))
                                 for x in rounds for s in x["price"].get("scans", [x["price"]])
                                 for w in s.get("wide_nodes", [])]
        arm["trace"] = trace
        arm["search_shared"] = shared          # phase O: the arm whose search this arm reused (None: its own)
        arm["solve_log"] = list(solvelog.LOG)  # every MIQP with its step (ptid/method/solvelog.py)
        arm["timing"] = {**{k: round(v, 1) for k, v in out.get("timing", {}).items()},   # seconds by stage (2026-12-03)
                         "end_steps": round(t_prune-t_end, 1), "prune_decided": round(t_done-t_prune, 1),
                         "certificate": round(time.perf_counter()-t_cert, 1)}
        row["arms"][name] = arm
    row["seconds"] = time.perf_counter()-t0
    return row


PRUNE = True        # development (seed 81): the proposed arm ends with prune(); rows record what it removed
DECIDED = True      # Algorithm 1's last step for basic and proposed and inside probing (2026-11-30, night; decided by me
                    # when the user asked me to): the decided tree, node_probe2.decided (a line kept only when its removal
                    # costs at least m). Not the builders: they are reported as they are. Not with a hidden source (E8).
KEEP_BETTER = True  # probing days keep the day's starting tree when Algorithm 1's rerun scores worse (node_probe2)
AGG_SHARE = .25     # an hour's orders move at most 25% of the feeder's mean hourly load (iteration 4)
ORDER_RULE = "shortlist"  # the hour's order: exact over the 6 most informative customers (iteration 5)
DEVICES = 0         # candidate (2026-11-30): temporary flexible devices per probing day at the most open meters (node_probe2)
KEEP_MARGIN = 0.    # candidate (2026-11-30, not yet run): M = a probing day changes the tree only by a decided margin

# E7 confirmation (EXPERIMENTS.md section 6, phase C). First registered 2026-11-30 before it runs (the user's reduced
# plan; seeds 93-94 later if it holds). Every row is reported; paired one-sided sign tests at 5%. Layouts (the user,
# 2026-11-30, before any confirmation run): the M set is the main case set; its A twins (the same networks, customers and
# days with plain homes) run on seed 91 only, to show what the microgrids change. Revised 2026-12-04 (the user: "fix F1
# to F4"), before any confirmation run: MAST accuracy is the accuracy (the user, 2026-12-04); x + 1 is judged against
# (x + 1) + 0 on the same days with the same Algorithm 1; basic = SB and proposed = X240 with the default day; and the
# old prediction 3 had already failed in development (N0_0 s83 keeps an uncertified false 32-meter line that the linear
# model prefers to the truth by 7.1). The predictions of 2026-11-30, for the record: 1. proposed finds more cabinet cables
# than basic (p < 0.05) and than every builder's tree; 2. at equal data, 7 + 1 certifies more cabinet cables than 8 + 0
# (p < 0.05); 3. no wrong decided line in any arm, no false cabinet line in M0 (or N0); 4. proposed has the best mean F1
# and the most meters with the right path, 7 + 1 at least as many right paths as 8 + 0; 5. proposed finds at least as
# many cabinet cables as basic in each of M1, M2s and M2p.
# Registered at the freeze (2026-12-04, D7; the user: "Yes, freeze"), before any confirmation run: prediction 2's rung is
# 5 + 1 against 6 + 0 (D6, the user, 2026-12-04: "use 5+1 as default, but leave space for change"). The method is the
# frozen one: X240 with p_s = 2 (model.P_S), the default day (PHI, KAPPA_HALF), probe.RB_MAX = 0.1 pu, probe_cert.Z_DAY
# = 0, node_probe2.PLACE_MARGIN = m + ln 50. Predictions 1, 3, 4 (its first part) and 5 read Algorithm 1 on the 8 days
# (`days`); prediction 2 and 4's second part read the rung (`rung`: Algorithm 1 on 6 days, (x + 1) + 0, and the 5 + 1
# split from the same days):
#   main_cases.py run  --loads edp --pool test --seeds 91,92 --layouts M1,M2s,M2p,M0 --per-seed 2 --limits mid
#                      --arms SB,X240 --budget 12,2000,30000,20000          (and --seeds 91 --layouts A1,A2s2,A2p,N0)
#   main_cases.py full (the same) --days 6 --splits 1 --no-fair
CONFIRM = dict(seeds=(91, 92), pool="test", layouts=("M1", "M2s", "M2p", "M0"), per_seed=2, limits="mid",
               days=8, rung=dict(days=6, splits=(1,)), budget=(12, 2000, 30000, 20000),   # 16 evaluations, 20 cabinet cables
               twins=dict(seeds=(91,), layouts=("A1", "A2s2", "A2p", "N0")))   # 8 more, 10 cabinet cables
PREDICTIONS = (
    "1. Proposed has higher MAST accuracy than basic (paired one-sided sign test over the evaluations, p < 0.05), and "
    "finds more cabinet lines than basic (p < 0.05) and than every builder's tree.",
    "2. At the registered rung, x + 1 has higher MAST accuracy than (x + 1) + 0 on the M set (paired one-sided sign "
    "test, p < 0.05), and on the A set it is worse on no more evaluations than it is better on.",
    "3. No wrong certificate in any arm (a certified line that is not true), and no certified false cabinet line in "
    "the controls (M0, N0); an uncertified false line there is reported as the linear model's limit.",
    "4. Proposed has the highest MAST accuracy and mean F1 of all methods (the builders, basic), and pooled over the "
    "evaluations x + 1 is at least as accurate (MAST) as (x + 1) + 0.",
    "5. Proposed finds at least as many cabinet lines as basic in each of M1, M2s and M2p.")


def prune(model, tree, gamma=.5, K=9, trace=None):
    """Drop lines that no longer pay their price: while some line's removal raises H by less than the extra price of
    its node (gamma ln(2^c - c - 2) at nodes wider than K children, 0 at narrower ones; the base price is in H), remove
    the one with the smallest margin. Pricing only adds lines, so a line added early can stop paying once a later line
    explains the same data. Returns (tree, removed lines). trace: a list that gets (line, H rise of its removal, the
    price it had to pay, its node's children) for each line removed (phase N, logging only)."""
    import math
    from ptid.method.sets import basis, children
    from ptid.runs.node_study import score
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
                worst = (margin, C, price, c)
        if worst is None:
            return tree, removed
        tree = [D for D in tree if D != worst[1]]
        removed.append(worst[1])
        if trace is not None:
            trace.append(dict(line=list(worst[1]), rise=round(worst[0]+worst[2], 4), price=round(worst[2], 4),
                              children=worst[3]))


def failed(f, what, out, e):
    """Log and record a failure (the evaluation, the part, the error and its traceback) in OUT.failed.jsonl."""
    import traceback
    print(f"FAILED {f.name} ({what}): {e!r}\n{traceback.format_exc()}", flush=True)
    write_row(Path(str(out)+".failed.jsonl"), dict(feeder=f.name, part=what, error=repr(e),
                                                    traceback=traceback.format_exc()))


def finished(job, f, what, out):
    """A worker's result, or None when it raised: the evaluation and the traceback go to the log and to OUT.failed.jsonl
    (every row is reported), and the other evaluations go on. Before 2026-12-02 one failed part (LAPACK's SVD, seed
    82-83 M ladder) stopped the whole run and lost every unfinished evaluation."""
    try:
        return job.result()
    except Exception as e:
        failed(f, what, out, e)
        return None


def log_line(make):
    """Print a finished evaluation's log line, made by make(), after its row is written. A line that fails to format
    is reported and the run goes on. An error in the run's own loop ends the loop; the pool then waits for every
    worker, and the finished rows are never written (2026-12-02: 15 of 16 arm S rows lost to KeyError 'D')."""
    try:
        print(make(), flush=True)
    except Exception as e:
        print(f"(log line failed, the row is written: {e!r})", flush=True)


def proposed_arm(arms):
    """The proposed arm among a run's arms: the one arm that is not a baseline (B, L). The probing ladder starts from
    its tree and runs its settings as Algorithm 1 inside the day. Before 2026-12-02 both were arm D whatever the run's
    arms were."""
    p = [a for a in arms if a not in BASELINES]
    if len(p) != 1:
        raise ValueError(f"arms {tuple(arms)}: the probing ladder needs exactly one proposed arm besides B and L")
    return p[0]


def arm_summary(row):
    """The log line of one finished evaluation: per arm, cabinet lines found, F1, extra lines and, when the arm has
    them, the certificates. It reads only the arms the row has. Until 2026-12-02 it read arm D's certificates, so a
    run without D (arm S) stopped writing rows after the first one; the workers finished and their rows were lost."""
    A = row["arms"]
    return (f"{row['feeder']['name']}: evidence {[round(x['evidence'], 1) for x in row['roots']]}; "
            + "; ".join(f"{k} {A[k]['found']} F1 {A[k]['f1']:.3f} extra {len(A[k].get('extra', []))}"
                        + (f" certified {A[k]['certified']}" if "certified" in A[k] else "") for k in A))


def with_settings(cases, args):
    """The evaluations with other days of data, noisier meters or other cabinet cables (EXPERIMENTS.md: E6, and the trap
    test of 8 + 1 against 9 + 0). The names stay the same, so each setting writes its own --out. A case fits when its
    start, its days and one more day lie inside the EDP profiles (481 hours); otherwise the run stops and says which."""
    cases = list(cases)
    if not (args.days or args.v_noise or args.cable_scale != 1.):
        return cases
    from dataclasses import replace
    out = []
    for f in cases:
        g = replace(f, **{k: v for k, v in (("hours", 24*args.days), ("v_noise", args.v_noise)) if v},
                    roots=tuple((c, r*args.cable_scale, p) for c, r, p in f.roots))
        if g.profiles and g.start+g.hours+24 > pool_profiles(g.pool).shape[1]:
            raise SystemExit(f"--days {args.days}: {f.name} starts at hour {f.start} and the profiles end at hour "
                             f"{pool_profiles(g.pool).shape[1]}")
        out.append(g)
    return out


def only_names(cases, names):
    """The cases named in `names` (feeder names; None: all). Every name must be a case of the run (phase N's repeats of
    single cases, 2026-12-13); otherwise the run stops and says which."""
    if not names:
        return list(cases)
    cases = [f for f in cases if f.name in names]
    missing = set(names)-{f.name for f in cases}
    if missing:
        raise SystemExit(f"--names: not cases of this run: {', '.join(sorted(missing))}")
    return cases


def run(args):
    out = Path(args.out)
    done = {r["feeder"]["name"] for r in read_rows(out)}
    if args.hidden:                             # E8: the twins; the PCC-ignored arms only where there is a source
        cases = hidden_instances(args.seeds, args.layouts or HIDDEN_LAYOUTS, args.per_seed, args.pool,
                                 args.hidden_places, args.hidden_shares, not args.no_controls, args.hidden_kind)
    else:
        cases = instances(args.seeds, args.widths or WIDTHS, args.r_levels or (MAIN_R if args.layouts else R_LEVELS),
                          mix=args.mixes[0], excitation=args.excitation, loads=args.loads, pool=args.pool,
                          cabinets=args.cabinets, layouts=args.layouts, kinds=args.kinds, per_seed=args.per_seed)
    cases = only_names(with_settings(cases, args), getattr(args, "names", None))
    todo = [f for f in cases if f.name not in done][:args.limit or None]
    print(f"{len(todo)} feeders to run ({len(done)} done, limits {args.limits}) -> {out}", flush=True)
    arms_of = (lambda f: args.hidden_arms if f.hidden else ("B", "D")) if args.hidden else (lambda f: args.arms)
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = {pool.submit(one, f, args.limits, 60., arms_of(f)): f for f in todo}
        for job in as_completed(jobs):
            row = finished(job, jobs[job], "run", out)
            if row is None:
                continue
            write_row(out, row)
            log_line(lambda: f"{arm_summary(row)}; {row['seconds']/60:.0f} min")


def case_of(fd):
    """The Case of a row's feeder record (node_study.feeder_dict of a Case)."""
    tup = lambda x: tuple(tup(y) for y in x) if isinstance(x, list) else x
    cls = Case
    if fd.get("feeder"):                        # E15: a real EDP feeder, with its own physics
        from ptid.runs.feeder_case import FeederCase as cls
    keys = {k: tup(fd[k]) for k in cls.__dataclass_fields__ if k in fd}
    keys["roots"] = tuple((tuple(k), r, p) for k, r, p in fd.get("roots", ()))
    return cls(**keys)


def right_paths(tree, f, meters=None):
    """Meters whose set of lines (their path to the transformer) is the true one: (right, of how many)."""
    true = set(map(tuple, f.truth()[0]))
    tree = set(map(tuple, canonical([tuple(C) for C in tree])))
    meters = range(f.n) if meters is None else meters
    ok = [{C for C in tree if i in C} == {C for C in true if i in C} for i in meters]
    return sum(ok), len(ok)


def mast_metrics(tree, f):
    """The root-preserving MAST distance to the truth (ptid.method.mast): the fewest meters to delete so that the
    found and true topologies agree on the rest. Complements right_paths, which marks every meter behind an inexact
    line."""
    from ptid.method import mast
    return mast.metrics(tree, f.truth()[0], f.n)


def path_table(rows, trees):
    """Meters with the right path, all and behind a root line, for each named tree getter (row -> tree or None)."""
    print("\n| tree | meters with the right path | behind a root line | MAST accuracy |")
    print("| --- | ---: | ---: | ---: |")
    for title, get in trees.items():
        a = b = c = d = e = 0
        for r in rows:
            t = get(r)
            if t is None:
                continue
            f = case_of(r["feeder"])
            behind = sorted({i for rl in f.root_lines() for i in rl})
            x, y = right_paths(t, f)
            u, v = right_paths(t, f, behind)
            a, b, c, d, e = a+x, b+y, c+u, d+v, e+mast_metrics(t, f)["mast_distance"]
        print(f"| {title} | {a}/{b} ({100*a/max(b, 1):.0f}%) | {c}/{d} ({100*c/max(d, 1):.0f}%) | "
              f"{b-e}/{b} ({100*(b-e)/max(b, 1):.1f}%) |")


def summary(args):
    """Root lines found per arm (B, L, D, whichever the rows hold) and D's certificate, by group and by evidence band;
    paired counts; accuracy (F1, extra lines, wrong decisions) and the controls."""
    from ptid.runs.node_probe2 import sign_p
    rows = read_rows(args.out)
    arms = list(rows[0]["arms"]) if rows else []        # every arm the rows hold (until 2026-12-02 only B, L, D)
    certs = [a for a in arms if "certified" in rows[0]["arms"][a] or "node_labels" in rows[0]["arms"][a]]
    lines = [(r, i, x) for r in rows for i, x in enumerate(r["roots"]) if x["evidence"] > 0]
    pct = lambda xs: f"{sum(xs)}/{len(xs)} ({100*np.mean(xs):.0f}%)" if xs else "-"
    cert = lambda r, i, a: r["arms"][a]["certified"][i] if "certified" in r["arms"][a] else \
        r["arms"][a]["node_labels"][i] == "decided"
    print(f"{len(rows)} feeders, {len(lines)} root lines with positive true evidence; limits "
          f"{sorted({r.get('limits', 'short') for r in rows})}\n")
    names = {a: a for a in arms}
    names.update(B="basic (B)", L="greedy at wide nodes (L)", D="proposed (D)")
    print("| group | lines | best builder's tree | builder pool | " + " | ".join(f"{names[a]} found" for a in arms)
          + "".join(f" | {a} certified" for a in certs) + " |")
    print("| --- | ---: | ---: | ---: |" + " ---: |"*(len(arms)+len(certs)))
    groups = {"all": lines}
    width = lambda r: len(r["feeder"]["kids"])
    for w in sorted({width(x[0]) for x in lines}):
        groups[f"{w} children"] = [x for x in lines if width(x[0]) == w]
    for k in ("one", "chain"):
        groups[k] = [x for x in lines if f"_{k}_" in x[0]["feeder"]["label"]]
    for lo, hi in ((0, 15), (15, 50), (50, 1e9)):
        groups[f"evidence {lo}-{hi if hi < 1e9 else 'up'}"] = [x for x in lines if lo < x[2]["evidence"] <= hi]
    for title, g in groups.items():
        print(f"| {title} | {len(g)} | {pct(['volt_m' in x['builders'] for _, _, x in g])} | "
              f"{pct([x['in_pool'] for _, _, x in g])} | "
              + " | ".join(pct([r['arms'][a]['found'][i] for r, i, _ in g]) for a in arms)
              + "".join(f" | {pct([cert(r, i, a) for r, i, _ in g])}" for a in certs) + " |")
    print("\nPaired, root lines found by one arm only:")
    for a in arms:
        for b in arms:
            if a < b:
                x = sum(r["arms"][a]["found"][i] and not r["arms"][b]["found"][i] for r, i, _ in lines)
                y = sum(r["arms"][b]["found"][i] and not r["arms"][a]["found"][i] for r, i, _ in lines)
                print(f"  {a} only {x}, {b} only {y}, sign test p = {sign_p(x, y):.3g}")
    print("\n| tree | mean F1 (all lines) | extra lines | decided wrong (pool labels) | extra lines over half the "
          "meters certified | lines in control trees (true) |")
    print("| --- | ---: | ---: | ---: | ---: | ---: |")
    ctl = [r for r in rows if not r["roots"]]
    f1 = {k: np.mean([r["builder_f1"][k] for r in rows]) for k in rows[0]["builder_f1"]}
    best = max(f1, key=f1.get)
    print(f"| best builder ({best}) | {f1[best]:.3f} | {sum(r['builder_extra'][best] for r in rows)} | - | - | "
          f"{sum(r['builder_extra'][best] for r in ctl)} extra |")
    settings = arm_settings(limits("mid"))
    for a in arms:
        A = [r["arms"][a] for r in rows]
        dec = sum(x.get("extra_decided", x.get("extra_node_decided", 0)) for x in A) if a in certs else "-"
        labelled = a not in settings or settings[a].labels       # arms without labels (N, S, S2) have no pool labels
        print(f"| {names[a]} | {np.mean([x['f1'] for x in A]):.3f} | {sum(len(x['extra']) for x in A)} | "
              f"{sum(x['decided_wrong'] for x in A) if labelled else '-'} | {dec} | "
              f"{sum(len(r['arms'][a]['tree']) for r in ctl)} "
              f"({sum(len(r['arms'][a]['tree'])-len(r['arms'][a]['extra']) for r in ctl)}) |")
    if "builder_trees" in rows[0]:
        names_b = list(rows[0]["builder_trees"])
        ok = {k: sum(right_paths(r["builder_trees"][k], case_of(r["feeder"]))[0] for r in rows) for k in names_b}
        bb = max(ok, key=ok.get)
        getters = {f"best builder by right paths ({bb})": lambda r, k=bb: r["builder_trees"][k]}
        getters.update({names[a]: (lambda r, a=a: r["arms"][a]["tree"]) for a in arms})
        path_table(rows, getters)
    print(f"\nMean minutes per feeder: {np.mean([r['seconds'] for r in rows])/60:.0f}")


def probe(args):
    """N10's equal-data comparison (8 + 0 against (8 - k) + k probing days) on each feeder, from the proposed tree of
    the run above (node_probe2.one, unchanged)."""
    from ptid.runs import node_probe2
    base = {r["feeder"]["name"]: r for r in read_rows(args.out)}
    out = Path(args.probe_out)
    done = {r["feeder"] for r in read_rows(out)}
    todo = [f for f in instances(args.seeds, args.widths or WIDTHS, args.r_levels or (MAIN_R if args.layouts else R_LEVELS), loads=args.loads,
                                 pool=args.pool, cabinets=args.cabinets, layouts=args.layouts, kinds=args.kinds, per_seed=args.per_seed)
            if f.name in base and f.name not in done][:args.limit or None]
    print(f"{len(todo)} feeders to probe ({len(done)} done) -> {out}", flush=True)
    with ProcessPoolExecutor(args.workers) as pool:          # N10's day (node_probe2.one) from arm D's tree, unchanged
        jobs = {pool.submit(node_probe2.one, f, base[f.name]["arms"]["D"]["tree"], args.splits): f for f in todo}
        fin = lambda x: f"{x['found']}/{x['certified']} w{x['wrong']} miss{x['missing_laterals']}"
        for job in as_completed(jobs):
            row = finished(job, jobs[job], "probe", out)
            if row is None:
                continue
            write_row(out, row)
            log_line(lambda: f"{row['feeder']}: 8+0 {fin(row['proposed'])}, finished {fin(row['proposed_finished'])}; "
                     + "; ".join(f"{8-int(k)}+{k} {fin(v['days'][-1])} {sum(d['cost'] for d in v['days']):.0f}CNY"
                                 for k, v in row["splits"].items()) + f"; {row['seconds']/60:.0f} min")


def ladder(args):
    from ptid.runs import node_probe2
    node_probe2.summary(argparse.Namespace(out=args.probe_out, confirm=args.out))
    base = {r["feeder"]["name"]: r for r in read_rows(args.out)}
    rows = [dict(r, feeder=base[r["feeder"]]["feeder"], base=base[r["feeder"]]) for r in read_rows(args.probe_out)]
    getters = {"basic, 8 + 0": lambda r: r["base"]["arms"]["B"]["tree"],
               "proposed, 8 + 0": lambda r: r["proposed"]["tree"],
               "proposed + root swap and polish, 8 + 0": lambda r: r["proposed_finished"]["tree"]}
    for k in sorted({k for r in rows for k in r["splits"]}, key=int):
        getters[f"proposed + probing, {8-int(k)} + {k}"] = lambda r, k=k: r["splits"][k]["days"][-1]["tree"]
    path_table(rows, getters)


def plot_case(f, ax, title, sources=()):
    """The feeder's circuit as a tree: transformer at the top, then cabinets, root lines, laterals, sub-laterals and
    homes (one dot per meter). sources: (bus, text) of E8's hidden-source places."""
    net, labels = f.network()
    kids_of, kind_of = {}, {}
    for e in net["branches"]:
        a, b = e["from_bus"], e["to_bus"]
        kids_of.setdefault(a, []).append(b)
        kind_of[b] = ("trunk" if a == 0 else "root line" if b >= 200 and b < 300 else "lateral" if 100 <= b < 200
                      else "sub-lateral" if 300 <= b < 400 else "service")
    x, y = {}, {}
    order = []

    def first(u):                              # the smallest meter below u: children drawn in meter order
        return u if u >= 1000 else 999 if u == 900 else min(first(b) for b in kids_of[u])

    def walk(u, d):
        y[u] = -d
        ch = sorted(kids_of.get(u, []), key=first)
        for b in ch:
            walk(b, d+1)
        if not ch:
            x[u] = len(order)
            order.append(u)
        else:
            x[u] = float(np.mean([x[b] for b in ch]))
    walk(0, 0)
    color = {"trunk": "#0b0b0b", "root line": "#eb6834", "lateral": "#2a78d6", "sub-lateral": "#1baf7a",
             "service": "#a9a8a2"}
    width = {"trunk": 2.2, "root line": 3.0, "lateral": 1.6, "sub-lateral": 1.6, "service": .8}
    for b, a in ((b, a) for a, bs in kids_of.items() for b in bs):
        k = kind_of[b]
        ax.plot([x[a], x[b]], [y[a], y[b]], color=color[k], lw=width[k], solid_capstyle="round", zorder=1)
    meters = [u for u in x if u >= 1000]
    ax.scatter([x[u] for u in meters], [y[u] for u in meters], s=9, color="#52514e", zorder=2)
    box = dict(boxstyle="round,pad=0.15", fc="#fcfcfb", ec="none")
    for host, text in sources:                 # E8: where the hidden source can hang (one per twin)
        sx, sy = x[host]+.6, y[host]-.55
        ax.plot([x[host], sx], [y[host], sy], color="#b5338a", lw=1.2, ls=(0, (2, 1.5)), zorder=1)
        ax.scatter([sx], [sy], s=120, marker="*", color="#b5338a", zorder=3)
        ax.annotate(text, (sx, sy), xytext=(6, -10), textcoords="offset points", fontsize=8, color="#b5338a",
                    bbox=box, zorder=4)
    main = bool(f.topo)                        # make_main: bus 1 is the LV board, root-line buses are cabinets
    cab = [u for u in x if 200 <= u < 300] if main else [u for u in x if u == 1 or 10 <= u < 100]
    ax.scatter([x[u] for u in cab], [y[u] for u in cab], s=70, marker="s", color="#0b0b0b", zorder=3)
    ax.scatter([x[0]], [y[0]], s=110, marker="^", color="#0b0b0b", zorder=3)
    ax.annotate("transformer", (x[0], y[0]), xytext=(8, 4), textcoords="offset points", fontsize=9, color="#0b0b0b")
    if main:
        ax.scatter([x[1]], [y[1]], s=40, marker="D", color="#0b0b0b", zorder=3)
        ax.annotate("LV board", (x[1], y[1]), xytext=(8, 4), textcoords="offset points", fontsize=8,
                    color="#52514e", bbox=box, zorder=4)
    else:
        for u in cab:
            ax.annotate("cabinet", (x[u], y[u]), xytext=(8, 4), textcoords="offset points", fontsize=8,
                        color="#52514e", bbox=box, zorder=4)
    for k, (kids, r, _) in enumerate(f.roots):
        if main:
            homes = len(f.root_lines()[k])
            text = f"cabinet: {1000*r:g} m\u03a9 cable, {homes} of {f.n} homes ({homes/f.n:.0%})"
        else:
            share = len(kids)/sum(1 for j in range(len(f.kids)) if f.cabinet_bus(j) == f.cabinet_bus(kids[0]))
            text = f"{1000*r:g} m\u03a9, {share:.0%} of the cabinet's children"
        ax.annotate(text, (x[200+k], y[200+k]), xytext=(8, -2), textcoords="offset points", fontsize=8,
                    color="#52514e", bbox=box, zorder=4)
    ax.set_title(title, fontsize=10, color="#0b0b0b", loc="left")
    ax.set_axis_off()


def plot(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from dataclasses import replace
    names = args.layouts or (HIDDEN_LAYOUTS if args.hidden else ("A1", "A2s", "A2p"))
    cases = [(make_main(k, 81), f"({k}) {MAIN[k]['note']}") for k in names]
    fig, axes = plt.subplots(len(cases), 1, figsize=(13, 4.4*len(cases)), facecolor="#fcfcfb")
    axes = np.atleast_1d(axes)
    words = {"cabinet": "hidden source behind the cabinet", "end": "at the end of a sub-lateral",
             "board": "on the LV board"}
    for ax, (f, title) in zip(axes, cases):
        ax.set_facecolor("#fcfcfb")
        src = [(replace(f, hidden=(p, .05, "homes")).source_host(), words[p]) for p in HIDDEN_PLACES] \
            if args.hidden else ()
        plot_case(f, ax, f"{title}: {f.n} meters", src)
    handles = [Line2D([], [], color=c, lw=w, label=k) for k, c, w in
               (("transformer and LV board", "#0b0b0b", 2.2), ("short cable to a cabinet (root line)", "#eb6834", 3.0),
                ("lateral", "#2a78d6", 1.6), ("sub-lateral", "#1baf7a", 1.6), ("service cable", "#a9a8a2", .8))]
    handles.append(Line2D([], [], color="#52514e", marker="o", ls="", ms=4, label="home (one meter)"))
    if args.hidden:
        handles.append(Line2D([], [], color="#b5338a", marker="*", ls="", ms=10,
                              label="hidden source, unmetered (one place per twin)"))
    fig.legend(handles=handles, loc="lower center", ncol=6, frameon=False, fontsize=9,
               title="Drawn as a tree, not to scale: a cabinet cable of 2.5 milliohm is about 20 m.", title_fontsize=8)
    fig.tight_layout(rect=(0, .035, 1, 1))
    out = Path(args.plot_out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150, facecolor=fig.get_facecolor())
    print("written", out)


def probe_one(f, D_tree, splits, budget, switches=(), arm="D"):
    """N10's equal-data ladder on one evaluation from the proposed tree D_tree: the certificate-driven day
    (probe_cert.one), or with the switch v1 the earlier day (node_probe2.one, with the probing budget: homes per
    order, CNY per hour, CNY per day, CNY per resolved question); the switches and Algorithm 1's arm are set in this
    worker."""
    from ptid.runs import node_probe2, probe_cert
    probe_settings(budget, switches, arm)
    return stamp((node_probe2.one if "v1" in switches else probe_cert.one)(f, D_tree, splits), budget, switches, arm)


def stamp(row, budget, switches, arm="D"):
    """The ladder row's settings: the budget, Algorithm 1's arm and limits inside probing, and the switches."""
    from ptid.runs.node_study import code_version
    homes, hour, day, value = budget
    row["code"] = code_version()               # the commit (F3, 2026-12-04; each rung's switches hold it too)
    row["budget"] = dict(homes=homes, cap_hour=hour, cap_day=day, value=value)
    row["refit_arm"] = arm
    row["refit_settings"] = PROBE_LIMITS
    row["switches"] = list(switches)
    return row


PROBE_BUDGET = (None, None, None, 20000.)    # the probing day's settings since the cleanup of 2026-12-27: no limit on the
                       # customers ordered, on an hour's CNY or on the day's CNY (each optional). The last number sets the
                       # trade-off psi = it / m, CNY per unit of the score H: how much spending a unit of expected
                       # evidence justifies. It is a tuning coefficient, not what a wrong tree costs
PROBE_LIMITS = "mid"   # Algorithm 1 inside probing (start of the ladder, end of each day): the proposed arm's settings
                       # with these limits (probe_settings' arm, D unless a run says otherwise). Until 2026-11-30
                       # (iterations 1-5) it was node_probe2's default, node_roots_e2e.settings(SHORT)["D"]: 20 s tree
                       # solves, a 30 s node MIQP, no warm start.


def world_kind(switches):
    """The participants' world a run's probing switches choose (households.WORLD; probe_settings sets it): "flat" with
    flat_world, "menus" with menus_world, else "battery" (D20, 2026-12-18)."""
    return "flat" if "flat_world" in switches else "menus" if "menus_world" in switches else "battery"


def probe_settings(budget, switches=(), arm="D"):
    """Set node_probe2's switches in this worker: the budget (homes per order, CNY per hour, CNY per day, CNY per
    resolved question), the order rule and cap, pruning and keep-better, and Algorithm 1's settings: arm `arm` with
    PROBE_LIMITS (until 2026-12-02 always arm D, also in runs of another arm).
    switches: v1 (the earlier day) and its candidates (devices, keep_margin, pf_orders, backoff, moves_first). The
    certificate-driven day's devices, stakes_weights and context_weights switches were removed at OF (2026-12-19; a
    replay of such a row runs at 71769df or earlier) and are refused. The certificate-driven day keeps the day's leader
    unless Algorithm 1's rerun beats it by m (node_probe2.refit with KEEP_MARGIN = m). The participants' world (ptid.runs.households; labelled
    sensitivities of the plan after the six findings, 2026-12-06): flat_world (the first freeze's offers and power
    factor: E4b's control), share20 / share60 (20% or 60% of the homes take part, not 40%), price05 / price2 (every
    offer's price, the M set's flat prices too, times 0.5 or 2: E14). The world is "battery" (D20, 2026-12-18: the M
    set's batteries carry their charge, households.Microgrids) unless flat_world or menus_world (the world of
    2026-12-06 to 2026-12-18: the M set's battery power as a fixed room every hour, households.Rooms) says otherwise;
    the A set's homes are the same in "menus" and "battery"."""
    from ptid.method import probe as P
    from ptid.runs import node_probe, node_probe2, probe_cert, probe_order_exact
    homes, hour, day, value = budget     # None: no such limit (PROBE_BUDGET, the default since the cleanup of 2026-12-27)
    homes = probe_order_exact.NO_LIMIT if homes is None else int(homes)
    hour, day = (math.inf if x is None else float(x) for x in (hour, day))
    node_probe2.HOMES = homes
    probe_order_exact.HOMES = homes    # the certificate-driven day's orders (before 2026-12-01 this stayed at the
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
    gone = [s for s in ("stakes_weights", "context_weights", *(() if v1 else ("devices",))) if s in switches]
    if gone:                                            # the day's weights are HG-W's (probe_cert.question_weights)
        raise ValueError(f"probe switches {gone} were removed at OF (2026-12-19): replay such rows at 71769df or "
                         "earlier")                     # (no_devices, the default, stays accepted: rows of 2026-11-30)
    for s in switches if v1 else ():
        if s != "v1":
            setattr(node_probe2, *{"devices": ("DEVICES", 2), "keep_margin": ("KEEP_MARGIN", node_probe2.M),
                                   "pf_orders": ("ORDER_TAN", TAN_PF), "backoff": ("BACKOFF", True),
                                   "moves_first": ("MOVES_FIRST", True)}[s])
    from dataclasses import replace
    from ptid.runs import households
    households.WORLD = world_kind(switches)
    households.SHARE = .2 if "share20" in switches else .6 if "share60" in switches else .4
    scale = .5 if "price05" in switches else 2. if "price2" in switches else 1.
    node_probe.PS = replace(node_probe.PS, price_up=node_probe.PS.price_up*scale,
                            price_down=node_probe.PS.price_down*scale)


def full_one(f, limit, splits, budget, switches=(), arms=("B", "D")):
    """One evaluation end to end in one worker (the earlier day, switch v1): basic and proposed (one; --arms D skips
    basic for a quick test), then the probing ladder on the proposed tree."""
    row = one(f, limit, arms=arms)
    a = proposed_arm(arms)
    return row, probe_one(f, row["arms"][a]["tree"], splits, budget, switches, a)


def part(f, what, budget, switches=(), D_tree=None, limit="mid", arms=("B", "D"), k=None):
    """One independent part of an evaluation, so the parts run side by side (probe_cert.head): "base" (basic and
    proposed, then the ladder's 8 + 0 rows from the proposed tree), "head" (those rows from a logged proposed tree),
    "passive" (the fair 8 + 0) or "split" ((8 - k) + k). The proposed arm is the one of `arms` that is not a baseline;
    Algorithm 1 inside probing runs its settings. Returns (the base row or None, the part)."""
    from ptid.runs import probe_cert
    a = proposed_arm(arms)
    row = one(f, limit, arms=arms) if what == "base" else None
    probe_settings(budget, switches, a)
    if what in ("base", "head"):
        return row, probe_cert.head(f, row["arms"][a]["tree"] if row else D_tree)
    return None, probe_cert.passive_rung(f) if what == "passive" else probe_cert.split_rung(f, k)


def part_cost(f, what, k, arms):
    """Rough length in Algorithm 1 runs times the meters, so the longest parts start first."""
    return f.n*{"split": 1+1.25*(k or 0), "base": .3+len(arms), "head": .3, "passive": 1.}[what]


def full(args):
    """basic, proposed and the probing ladder. Each evaluation's parts (part) run side by side, longest first (8
    evaluations and one split on 16 workers: about two Algorithm 1 runs and a day instead of four in a row); its ladder
    row is written once all its parts are in. With the switch v1, one worker per evaluation as before."""
    from ptid.runs import probe_cert
    out, pout = Path(args.out), Path(args.probe_out)
    done = {r["feeder"] for r in read_rows(pout)}
    base = {r["feeder"]["name"]: r for r in read_rows(out)}
    todo = [f for f in with_settings(instances(args.seeds, args.widths or WIDTHS, args.r_levels or
                                               (MAIN_R if args.layouts else R_LEVELS), loads=args.loads, pool=args.pool,
                                               cabinets=args.cabinets, layouts=args.layouts, kinds=args.kinds,
                                               per_seed=args.per_seed), args)
            if f.name not in done][:args.limit or None]
    print(f"{len(todo)} evaluations to run ({len(done)} done), budget {args.budget} -> {out}, {pout}", flush=True)
    sw = args.probe_switches
    if "v1" not in sw and args.splits:          # an M case in the battery world runs one probing day: refused at once,
        for f in todo:                          # before any part runs (probe_cert.battery_days; --splits 1 or
            probe_cert.battery_days(f, max(args.splits), world_kind(sw))   # menus_world for the others)
    a = proposed_arm(args.arms)                 # the ladder starts from this arm's tree and runs it inside probing
    print(f"proposed arm {a}: the ladder starts from its tree, Algorithm 1 inside probing runs its settings", flush=True)
    fin = lambda x: f"{x['found']}/{x['certified']} w{x['wrong']}"

    def report(row, pr):
        if row is not None:
            write_row(out, row)
            log_line(lambda: arm_summary(row))
        if pr is not None:
            write_row(pout, pr)
            log_line(lambda: f"   ladder {pr['feeder']}: 8+0 {fin(pr['proposed'])}; "
                     + "; ".join(f"{8-int(k)}+{k} {fin(v['days'][-1])} {sum(d['cost'] for d in v['days']):.0f}CNY"
                                 for k, v in pr["splits"].items()) + f"; {pr['seconds']/60:.0f} min")

    with ProcessPoolExecutor(args.workers) as pool:
        if "v1" in sw:
            jobs = {(pool.submit(probe_one, f, base[f.name]["arms"][a]["tree"], args.splits, args.budget, sw, a)
                     if f.name in base else pool.submit(full_one, f, args.limits, args.splits, args.budget, sw,
                                                           args.arms)): (f, "all", None)
                    for f in todo}
        else:
            parts = [(f, w, k) for f in todo for w, k in [("head" if f.name in base else "base", None),
                                                          *[("passive", None)][:not args.no_fair],
                                                          *(("split", k) for k in args.splits)]]
            parts.sort(key=lambda p: -part_cost(*p, args.arms))
            jobs = {pool.submit(part, f, w, args.budget, sw, base[f.name]["arms"][a]["tree"] if w == "head" else None,
                                args.limits, args.arms, k): (f, w, k) for f, w, k in parts}
        got = {f.name: {} for f in todo}
        for job in as_completed(jobs):
            f, w, k = jobs[job]
            res = finished(job, f, f"{w} {k or ''}".strip(), pout)
            if res is None:
                continue
            if w == "all":
                report(*(res if isinstance(res, tuple) else (None, res)))
                continue
            row, piece = res
            report(row, None)
            g = got[f.name]
            g["head" if w == "base" else w, k] = piece
            if len(g) == 1+(not args.no_fair)+len(args.splits):
                try:                            # an error here would end the loop and lose every later row
                    pr = stamp(probe_cert.assemble(g["head", None], g.get(("passive", None)),
                                                   {s: g["split", s] for s in args.splits}), args.budget, sw, a)
                except Exception as e:
                    failed(f, "assemble", pout, e)
                    continue
                report(None, pr)


PROP_ARMS = ("WGT", "W0T", "W0NT", "WGBT")    # PROP and its ablations: their line price is P2


def prop_penalty(arms):
    """P2 as the default line price of PROP. With PTID_PENALTY set, that price is used as before. Unset, the module's
    default is the historical one ("orig"): runs of PROP_ARMS alone then get "p2" (in the environment too, for the
    workers), runs without them keep "orig", and a mixture is refused, since its arms would need different prices."""
    if "PTID_PENALTY" in os.environ:
        return
    prop = [a for a in arms if a in PROP_ARMS]
    if not prop:
        return
    if len(prop) < len(arms):
        raise SystemExit(f"arms {','.join(arms)}: PROP's line price is P2, the others' default the historical one; set "
                         "PTID_PENALTY to p2 or orig")
    os.environ["PTID_PENALTY"] = model_module.PENALTY = "p2"
    print("line price: P2 (PROP's default)", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("show", "run", "summary", "probe", "ladder", "check", "scan", "plot", "full",
                                       "hidden-check", "hidden-summary"))
    p.add_argument("--hidden", action="store_true", help="E8: the hidden-source twins (run, plot)")
    p.add_argument("--hidden-places", type=lambda s: tuple(s.split(",")), default=HIDDEN_PLACES)
    p.add_argument("--hidden-shares", type=lambda s: tuple(float(x) for x in s.split(",")), default=HIDDEN_SHARES)
    p.add_argument("--hidden-arms", type=lambda s: tuple(s.split(",")), default=HIDDEN_ARMS,
                   help="arms on the twins with a source (the twins without one run B and D)")
    p.add_argument("--hidden-kind", default=None, choices=(*HIDDEN_KINDS, "pv"),
                   help="E5: one kind for every twin (pv: unmetered generation); default: by layout and draw")
    p.add_argument("--no-controls", action="store_true",
                   help="E8: skip the twins without a source (N11's rows of the same evaluations serve)")
    p.add_argument("--budget", type=lambda s: tuple(None if x == "none" else float(x) for x in s.split(",")),
                   default=PROBE_BUDGET,
                   help="probing: the most customers an hour, CNY an hour, CNY a day (each a number or none), and the "
                        "trade-off value psi m (CNY)")
    p.add_argument("--plot-out", default=str(HERE/"figures"/"main_case_cabinets.png"))
    p.add_argument("--loads", choices=("synthetic", "edp"), default="synthetic")
    p.add_argument("--pool", choices=("dev", "test"), default="dev")
    p.add_argument("--cabinets", type=int, default=1)
    p.add_argument("--layouts", type=lambda s: tuple(s.split(",")), default=None, help="main case: a,c")
    p.add_argument("--kinds", type=lambda s: tuple(s.split(",")), default=("one", "chain"))
    p.add_argument("--per-seed", type=int, default=4, help="main case: load draws per layout and seed")
    p.add_argument("--r-levels", type=lambda s: tuple(float(x) for x in s.split(",")), default=None)
    p.add_argument("--check-out", default=str(CHECK_OUT))
    p.add_argument("--mixes", type=lambda s: s.split(","), default=["base"])
    p.add_argument("--widths", type=lambda s: tuple(int(x) for x in s.split(",")), default=None)
    p.add_argument("--excitation", type=float, default=.32)
    p.add_argument("--limits", choices=("short", "mid", "full"), default="short")
    p.add_argument("--no-fair", action="store_true", help="full: skip the fair 8 + 0 (the ladder's own Algorithm 1 run "
                   "on the 8 passive days), for a quick check")
    p.add_argument("--arms", type=lambda s: tuple(s.split(",")), default=("B", "D"),
                   help="B (basic), D (proposed); L (greedy at wide nodes) is an ablation, not a case-study baseline")
    p.add_argument("--out", default=str(OUT))
    p.add_argument("--probe-out", default=str(PROBE_OUT))
    p.add_argument("--splits", type=lambda s: tuple(int(x) for x in s.split(",")), default=(1, 2, 3))
    p.add_argument("--probe-switches", type=lambda s: tuple(x for x in s.split(",") if x), default=(),
                   help="probing (full): the world and price switches (probe_settings); v1 for the earlier day, with "
                        "its candidates devices, keep_margin, pf_orders, backoff, moves_first (the certificate-driven "
                        "day's devices, stakes_weights and context_weights were removed at OF, 2026-12-19)")
    p.add_argument("--days", type=int, default=0, help="run, full (E6, the trap test): days of data per evaluation (0: the case's 8)")
    p.add_argument("--v-noise", type=float, default=0.,
                   help="run, E6: relative noise of a voltage reading (0: the case's 5e-4)")
    p.add_argument("--cable-scale", type=float, default=1.,
                   help="run, E6: the cabinet cables' resistance times this (main cases: r = 0.0025 ohm)")
    p.add_argument("--seeds", type=lambda s: tuple(int(x) for x in s.split(",")), default=(81,))
    p.add_argument("--p-s", type=int, choices=(0, 1, 2), default=None,
                   help="p_s on every feeder, in Algorithm 1 and probing (model.P_S; default 2 since 2026-12-04; 0: the "
                        "measured rule, the default until then)")
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--names", type=lambda s: frozenset(x for x in s.split(",") if x), default=None,
                   help="run: only these cases (feeder names, comma-separated; phase N's repeats)")
    args = p.parse_args()
    if args.p_s is not None:                    # set before any worker starts, so every process sees it
        os.environ["PTID_P_S"] = str(args.p_s)
        model_module.P_S = args.p_s or None
    if args.command in ("run", "ladder", "full"):
        prop_penalty(args.arms)
    {"show": show, "run": run, "summary": summary, "probe": probe, "ladder": ladder, "check": check,
     "scan": scan, "plot": plot, "full": full, "hidden-check": hidden_check,
     "hidden-summary": hidden_summary}[args.command](args)


if __name__ == "__main__":
    main()
