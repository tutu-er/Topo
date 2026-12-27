"""The screened real feeders (experiments/node_miqp/screened_feeders/PLAN_SF.md; the user, 2026-12-26): the seven EDP
development feeders without their inactive and near-zero-load customers, at the recorded load scale, and their EDP-M
twins, whose microgrids have equipment sized to each customer's consumption (M-Adaptive).

Layouts (feeder_case.make_feeder builds them, so make_main does too once diagnostics/edp_wg.install has run):
  F101S   the screened feeder, homes only, loads x 1                              draws 0, 1 (the physical draw)
  F101S3  the same with loads x 3 (the matched reference; the first real-feeder runs' load convention)  draws 0, 1
  F101SM  the same as F101S with M-Adaptive resources    draws 0-3: physical draw k % 2, resource configuration k // 2
  F101S3M the same as F101S3 with M-Adaptive resources sized to the scaled demand (the user, 2026-12-27: exploratory)  draws 0-3
  F101S2, F101S2M  as F101S3 and F101S3M with loads x 2 (the user, 2026-12-27)  draws 0, 1 and 0-3

Customers. edp_feeder.feeder_loads keeps the customers whose recorded demand has a mean of at least 0.05 kW over the
record's first five days (hours 0-119). The network and the truth are derived again from the customers left, with lines
from 0.5 milliohm a phase conductor on (edp_feeder.spec): unloaded spurs go, unloaded series paths become one line with
the summed impedance, lines with equal customers cannot occur twice.

Everything a kept customer had in the unscreened case it keeps (`unscreened`): its service cable, power factors,
quarter-hour load noise and meter errors are that customer's columns of the unscreened feeder's draws (feeder_case's
streams), and so are the PCC voltage and its meter. So S3 differs from the unscreened x 3 case (real_feeders/PLAN_RF.md,
RF2) in the removed customers alone, S from S3 in the load alone, SM from S in the resources alone. The excluded
customers' power is removed from the simulation, so no unmetered load is introduced.

Physical draw 1 has its own random meter noise (stream 9101, as in RF2); both draws share the load record and the fixed
gain errors: two simulations of one feeder, not two feeders. Every case starts at the record's first hour.

M-Adaptive (the user, 2026-12-26; a scenario assumption, not a measured distribution of installed equipment): each kept
customer is a microgrid with probability 0.6; its PV is s U(2, 4) kWp and its battery s U(3, 6) kW with 4 hours, where
s = min(1, E / E_REF), E its mean recorded demand per day over the first five days and E_REF the median of the same
number over the development load pool at the main cases' x 3. So a microgrid keeps the main M sets' size of equipment
relative to its demand. The rest is the M sets' own model (main_cases.DERS["mg_balanced"], Case.mg_net,
households.Microgrids): self-consumption control, half charge at the start, unity power factor, the contracted import of
14.5 kW. The resource streams (participation, sizes, roofs, the PV window and its noise) are keyed by the SM case's own
name, apart from every load, cable and meter stream.

S3M (screened_feeders/PLAN_X3M.md): S3's loads, and s = min(1, 3 E / E_REF), so a microgrid keeps its size relative to
the scaled demand. It draws from the SM case's own resource streams (`twin`): the same microgrids, unscaled sizes,
roofs, PV window and PV noise. The hour's cap is a share of the scaled gross demand by itself (probe_cert.order_cap).
S2M (screened_feeders/PLAN_X2M.md): the same at loads x 2, s = min(1, 2 E / E_REF)."""
from __future__ import annotations

import zlib
from dataclasses import dataclass, replace
from functools import lru_cache

import numpy as np

from ptid.cases import edp_feeder as E
from ptid.runs import feeder_case as FC
from ptid.runs.main_cases import LOAD_SCALE
from ptid.runs.node_study import BASE_KW, Meters

BASES = {"F101": "48_4", "F397": "39_7", "F34": "37_1", "F95": "47_1", "F83": "45_1", "F100": "48_3", "F36": "37_4"}
PCC = {"48_4": "48", "39_7": "39", "37_1": "37", "47_1": "47", "45_1": "45", "48_3": "48", "37_4": "37"}
KINDS = {"S": 1., "S3": LOAD_SCALE, "SM": 1., "S3M": LOAD_SCALE, "S2": 2., "S2M": 2.}       # the load scale of each kind
DRAWS = {"S": 2, "S3": 2, "SM": 4, "S3M": 4, "S2": 2, "S2M": 4}
DROP_BELOW = .5e-3                                  # ohm a phase conductor: the network-reduction threshold (RF2's)
RECORD = 480                                        # hours used of the record (its 481st value begins a 21st day)
SEED_ONLY = 81                                      # the development seed of the real feeders
STREAM = {0: None, 1: 9101}                         # the physical draw's random meter noise (None: the case's seed)
E_REF = 13.7655                                     # kWh a day: the development pool's median at x 3 over hours 0-119
LAYOUTS = {b+k: (b, k) for b in BASES for k in KINDS}


def register():
    """The screened feeders in edp_feeder's and feeder_case's tables (values are equal at every call)."""
    for base, head in BASES.items():
        E.FEEDERS.setdefault(head, dict(pcc=PCC[head], head=head))
        E.FEEDERS.setdefault(head+"s", dict(pcc=PCC[head], head=head, screen=True, drop_below=DROP_BELOW))
        FC.LAYOUTS.setdefault(base, head)
        for k in KINDS:
            FC.LAYOUTS.setdefault(base+k, head+"s")


@lru_cache(maxsize=None)
def kept(base):
    """The kept customers' indices in the unscreened feeder's meter order, in the screened feeder's meter order."""
    register()
    old = {c[0]: i for i, c in enumerate(E.customers(BASES[base]))}
    return tuple(old[c[0]] for c in E.customers(BASES[base]+"s"))


@lru_cache(maxsize=None)
def daily_kwh(base):
    """Each kept customer's mean recorded demand (kWh a day) over the screening hours."""
    return tuple(float(x) for x in 24*E.profiles(BASES[base]+"s")[:, :E.SCREEN_HOURS].mean(axis=1))


class KeptMeters(Meters):
    """The unscreened feeder's meters read at the kept customers: each kept meter's gains and noise are its own."""

    def __init__(self, f):
        self.case, self.at = f, np.array(kept(f.base))
        old = replace(f.unscreened(), v_noise=f.v_noise)
        super().__init__(old)
        if STREAM[f.physical] is not None:
            self.f = replace(old, seed=STREAM[f.physical])      # read() takes only the noise stream and n from it

    def read(self, hour0, p, q, v, v0, s):
        wide = np.zeros((len(p), self.f.n))
        full = []
        for a in (p, q, v):
            w = wide.copy()
            w[:, self.at] = a
            full.append(w)
        out = super().read(hour0, *full, v0, s)
        return {k: a[:, self.at] if a.ndim == 2 else a for k, a in out.items()}


@dataclass(frozen=True)
class ScreenedCase(FC.FeederCase):
    base: str = ""                  # the EDP layout (F101)
    kind: str = ""                  # S, S3, SM, S3M, S2 or S2M
    physical: int = 0               # the unscreened case's draw whose cables, factors and noise the customers keep
    configuration: int = 0          # SM, S3M, S2M: the resource configuration

    @lru_cache(maxsize=None)
    def unscreened(self):
        """The unscreened case of the physical draw, from hour 0, with this case's hours and load scale."""
        return replace(FC.make_feeder(self.base, self.seed, self.physical), start=self.start, hours=self.hours,
                       scale=self.scale)

    def spare(self, extra_hours):
        """The hours after the case's own that the record holds (a 20-day case has no spare day)."""
        return min(extra_hours, RECORD-self.start-self.hours)

    def services(self):
        return self.unscreened().services()[list(kept(self.base))]

    def meters(self):
        return KeptMeters(self)

    def demand(self, extra_hours=24):
        p, v0 = self.unscreened().demand(self.spare(extra_hours))
        return p[:, list(kept(self.base))], v0

    def loads(self, extra_hours=24):
        """P and Q of the kept customers as in the unscreened case; with microgrids P is each one's net power, Q the loads'."""
        p, q, v0 = self.unscreened().loads(self.spare(extra_hours))
        at = list(kept(self.base))
        p, q = p[:, at], q[:, at]
        return (self.mg_net(p*BASE_KW)/BASE_KW if self.der else p), q, v0

    def resource_scale(self):
        """s_i of M-Adaptive: the customer's daily demand at the case's load scale over the reference, at most 1."""
        return np.minimum(1., self.scale*np.array(daily_kwh(self.base))/E_REF)

    def mg(self):
        """The M sets' draw (from the SM case's own stream) with every capacity times s_i."""
        is_mg, kwp, orient, bat, kwh, tou = super().mg()
        s = self.resource_scale()
        return is_mg, s*kwp, orient, s*bat, s*kwh, tou


def make(layout, seed, index=0):
    """One screened case, 8 days long (the callers replace `hours`)."""
    register()
    base, kind = LAYOUTS[layout]
    if seed != SEED_ONLY or index not in range(DRAWS[kind]):
        raise SystemExit(f"refused: {layout}, seed {seed}, draw {index}")
    feeder = BASES[base]+"s"
    kids, roots = FC.structure(feeder)
    n = sum(sum(k) for k in kids)
    label = f"edp_feeder_{layout}_{index}"
    return ScreenedCase(kids=kids, roots=roots, label=label, seed=seed, profiles=tuple(range(n)),
                        pool=f"feeder_{feeder}", start=0, scale=KINDS[kind], feeder=feeder, drop=E.spec(feeder)["drop"],
                        three_phase=True, der="mg_balanced" if kind.endswith("M") else "", base=base, kind=kind,
                        physical=index % 2, configuration=index//2,
                        twin=f"edp_feeder_{base}SM_{index}" if kind in ("S3M", "S2M") else "")


def household(name):
    """The name of the S (S3, S2) case with the same customers, loads and meters as an SM (S3M, S2M) case."""
    f = make(name.split("_feeder_")[1].split("_")[0], SEED_ONLY, int(name.split("_")[4]))
    return make(f.base+f.kind[:-1], SEED_ONLY, f.physical).name


def reference_kwh():
    """E_REF computed again from the development pool."""
    from ptid.runs.main_cases import pool_profiles
    return float(np.median(LOAD_SCALE*24*pool_profiles("dev")[:, :E.SCREEN_HOURS].mean(axis=1)))


def key_of(label, seed):
    return zlib.crc32(f"{label}|{seed}".encode())
