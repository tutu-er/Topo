"""A real EDP feeder as a main-case evaluation (ptid.cases.edp_feeder; EXPERIMENTS.md E15, the user, 2026-12-06).

Layout `F397`: feeder 39_7 of transformer TD400895, its 68 customers in meter order kid by kid (1036, 1034, 1033, 1030).
In the main cases' terms it is a layout with two cabinets in series: children = the four loaded buses, the first cabinet
line (1035 -> 1032, 3.832 milliohm) holds buses 1034, 1033 and 1030 (53 meters), the second (1032 -> 1031, 1.875
milliohm) buses 1033 and 1030 (35 meters). Arranged as the main cases (make_main): each evaluation (seed, index) draws
its start day from its own stream, 8 days and a spare day of hourly readings, profiles times LOAD_SCALE capped at
FUSE_KW, 4% quarter-hour noise, the same PCC voltage and meter errors. What differs (edp_feeder's labelled assumptions):
the feeder's own customers and impedances, services drawn per meter, the power factor drawn per meter and hour
(0.90-0.99), and the three-phase four-wire LinDistFlow that makes the voltages (`flow`), which node_study.Simulator calls
in place of the balanced AC power flow.

Adjusted (the user, 2026-12-06: "drop the three lines"): three of the bus lines are 1 m cables (1035 -> 1036,
1032 -> 1034, 1031 -> 1033: 0.21-0.23 milliohm a conductor, a tenth of the 9 m target). They are dropped (`drop`): those
buses' meters have their services straight from the junction, in the physics, in the drawn network and in the truth.
The truth is then three lines and no floor: the two cabinet lines (53 and 35 meters) and 1030's 16.9 m lateral (13).
"""
from __future__ import annotations

import zlib
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from ptid.cases import edp_feeder as E
from ptid.method.sets import canonical
from ptid.runs.main_cases import DATA_HOURS, FUSE_KW, LOAD_SCALE, Case, later_days
from ptid.runs.node_study import BASE_KV, BASE_MVA, SEED

# E15's longer data (2026-12-06): the start is drawn so that SPAN_DAYS days and a spare day fit in the 20 days, so
# every case runs 8, 12 and 16 days from one start, the shorter lengths the first days of the longer (main_cases --span).
# 8 (the default) keeps every earlier E15 row's start.
SPAN_DAYS = 8

LAYOUTS = {"F397": "39_7",      # TD400895 feeder51: two cabinet lines in series (3.83, 1.88 milliohm), 68 meters
           "F34": "37_1",       # TD006563 feeder34: like A2s, 61 and 44 meters behind 4.26 and 4.17 milliohm; 78 meters
           "F95": "47_1",       # TD009183 feeder95: three in series, 56, 33, 32 of 74 meters at 7.56, 8.01, 3.26 milliohm
           "F83": "45_1",       # TD008656 feeder83: like A1, 35 of 51 meters behind 3.03 milliohm
           "F36": "37_4",       # TD006563 feeder36: like 39_7, 39, 27, 16 of 52 meters in series (the user, 2026-12-06:
                                # "seek more cases in EDP that has similar structure")
           "F100": "48_3",      # TD402085 feeder100: 34 at 6.93 holding 33 at 1.48 milliohm, of 49 meters (in series)
           "F101": "48_4",      # TD402085 feeder101: 49, 21, 15 of 50 meters in series
           "FIEEE": "ieee",     # IEEE European LV Test Feeder: 55 single-phase homes, 50 group lines (EDP pool loads)
           "FIEEEM": "ieee"}    # FIEEE with the M cases' homes (der mg_balanced: 60% microgrid PCC nodes, PV and a
                                # battery), the twin of FIEEE: the same profiles, days, power factors and noise
DER_OF = {"FIEEEM": "mg_balanced"}      # the user, 2026-12-06: "test by change the load mode to which M cases using"
TWIN_OF = {"FIEEEM": "FIEEE"}
SERVICE = (.015, .025)          # ohm, loop (phase + neutral), as the main cases' services
PF = (.90, .99)                 # power factor range, drawn per meter and hour


@lru_cache(maxsize=None)
def structure(feeder):
    """(kids, roots) of the feeder in main_cases.Case's form; roots carry the phase conductor's resistance."""
    spec = E.spec(feeder)
    sizes = {}
    for _, bus, _, _ in E.customers(feeder):
        sizes[bus] = sizes.get(bus, 0)+1
    kids = tuple((sizes[k],) for k, _ in spec["kids"])
    roots = tuple((inside, E.path(feeder, a, b)[0], parent) for inside, a, b, parent in spec["roots"])
    return kids, roots


@dataclass(frozen=True)
class FeederCase(Case):
    feeder: str = ""            # the edp_feeder name (its presence marks the case in a row's feeder record)
    drop: tuple = ()            # loaded buses whose cable from the junction is dropped (meters at the junction)
    three_phase: bool = False   # every customer a balanced three-phase load (the user, 2026-12-06: "treat all the
                                # system as a three phases system, load at three phase, line at three phases"); False
                                # (rows before then): each customer on its dataset phases

    def kept(self, j):
        """Whether kid j keeps its cable from the junction."""
        return E.spec(self.feeder)["kids"][j][0] not in self.drop

    def fuse_kw(self):
        """A main fuse per phase: a three-phase customer's hourly kW is capped at three times a house's."""
        return np.array([FUSE_KW*len(ph) for ph in self.dataset_phases()])

    def truth(self):
        """Case.truth without the dropped buses' meter sets."""
        km = self.kid_meters()
        flat = canonical([m for j, m in enumerate(km) if len(m) >= 2 and self.kept(j)])
        return canonical([*flat, *self.root_lines()]), flat, None

    @property
    def blocks(self):           # node_study.Meters seeds its gains with it
        return len(self.kids)

    def dataset_phases(self):
        """Each customer's phases as the dataset connects it."""
        return [c[2] for c in E.customers(self.feeder)]

    def meter_phases(self):
        """The phases each meter's load is split over in the physics: all three with three_phase."""
        return [(0, 1, 2)]*self.n if self.three_phase else self.dataset_phases()

    @lru_cache(maxsize=None)
    def services(self):
        """Each meter's service loop resistance (ohm), drawn from the case's own stream."""
        rng = np.random.default_rng([SEED, 21, self.key])
        if E.FEEDERS[self.feeder].get("data") == "ieee":
            return np.zeros(self.n)             # its service cables are lines of the tables (the kids' cables)
        return rng.uniform(*SERVICE, self.n)

    def network(self):
        """A balanced single-phase picture for plots and reports (phase conductors; services as loops). The data
        are made by `flow`, not by this circuit."""
        spec = E.spec(self.feeder)
        lines, labels = [], list(range(1000, 1000+self.n))

        def edge(a, b, z):
            lines.append(dict(from_bus=a, to_bus=b, r_ohm=float(z[0]), x_ohm=float(z[1]), status=True))
        edge(0, 1, E.path(self.feeder, spec["pcc"], spec["cabinet"]))
        for k, (inside, a, b, parent) in enumerate(spec["roots"]):
            edge(1 if parent < 0 else 200+parent, 200+k, E.path(self.feeder, a, b))
        r = self.services()
        for j, ((bus, junction), meters) in enumerate(zip(spec["kids"], self.kid_meters())):
            at = 100+j if self.kept(j) else self.parent(j)
            if self.kept(j):
                edge(self.parent(j), at, E.path(self.feeder, junction, bus))
            for i in meters:
                edge(at, labels[i], (r[i], .4*r[i]))
        buses = sorted({e[k] for e in lines for k in ("from_bus", "to_bus")})
        return dict(root_bus=0, buses=[dict(bus_id=b) for b in buses], branches=lines, base_kv=BASE_KV,
                    base_mva=BASE_MVA), labels

    def loads(self, extra_hours=24):
        """P as the main cases (Case.demand on the feeder's own profiles); Q from a power factor drawn per meter and
        hour, uniform in PF (drawn for DATA_HOURS, later days from their own streams: the same data at any length)."""
        p, v0 = self.demand(extra_hours)
        H = self.hours+extra_hours
        key = [SEED, 20, self.key]
        rng = np.random.default_rng(key)
        u = rng.uniform(*PF, size=(DATA_HOURS, self.n))
        for day in later_days(key, H):
            u = np.vstack([u, day.uniform(*PF, size=(24, self.n))])
        tan = np.tan(np.arccos(u[:H])).repeat(4, axis=0)
        if self.der:                            # Case.loads' microgrid nodes: P is each node's net power (mg_net);
            from ptid.runs.node_study import BASE_KW    # Q stays the loads' (the DERs at unity power factor)
            return self.mg_net(p*BASE_KW)/BASE_KW, p*tan, v0
        return p, p*tan, v0

    @lru_cache(maxsize=None)
    def coupling(self, rotate=True):
        """K (3n x 3n complex, per-phase pu): V_i,phi^2 = V0^2 - 2 Re sum_{j, psi} K[3i+phi, 3j+psi] conj(S_j,psi),
        S per-phase pu. K sums, over the elements both meters' paths share, z_phase delta(phi, psi) + z_neutral
        e^{j(theta_psi - theta_phi)}: the drop of phase phi's voltage to the local neutral in a four-wire element is
        z_p I_phi + z_n (I_a + I_b + I_c), linearized at 1 pu with the phases 120 degrees apart. rotate=False: the
        same sum without the rotation (Z, the impedance from phase currents to drops: the losses are I^H Z I)."""
        spec, zb = E.spec(self.feeder), BASE_KV**2/BASE_MVA
        rot = np.exp(1j*(E.THETA[None, :]-E.THETA[:, None])) if rotate else np.ones((3, 3))
        M = lambda z: (np.diag([complex(z[0], z[1])]*3)+complex(z[2], z[3])*rot)/zb
        km, n = self.kid_meters(), self.n
        shared = [(range(n), M(E.path(self.feeder, spec["pcc"], spec["cabinet"])))]
        for inside, a, b, _ in spec["roots"]:
            shared.append(([i for j in inside for i in km[j]], M(E.path(self.feeder, a, b))))
        for j, ((bus, junction), meters) in enumerate(zip(spec["kids"], km)):
            if self.kept(j):
                shared.append((meters, M(E.path(self.feeder, junction, bus))))
        K = np.zeros((3*n, 3*n), complex)
        for meters, m in shared:
            idx = np.array([3*i+ph for i in meters for ph in range(3)])
            K[np.ix_(idx, idx)] += np.tile(m, (len(meters), len(meters)))
        r, phases = self.services(), self.meter_phases()
        for i in range(n):                       # the service: half the loop in each conductor
            z = (r[i]/2, .4*r[i]/2, r[i]/2, .4*r[i]/2)
            ph = list(phases[i])
            K[np.ix_([3*i+a for a in ph], [3*i+b for b in ph])] += M(z)[np.ix_(ph, ph)]
        return K

    def flow(self, p, q, v0, extra=None):
        """Meter voltages (slots x meters, pu) and the PCC's complex power from the meters' total P and Q (pu of
        BASE_KW): each meter's power on its phases (a three-phase meter's split equally), per-phase pu (base BASE_KW /
        3); a three-phase meter reads the mean of its three phase voltages. The PCC power is the meters' plus the
        losses of the phase and neutral conductors, I^H Z I with the currents at 1 pu (I_phi = conj(S_phi) e^{j
        theta_phi}), in the same linearization."""
        if extra is not None:
            raise ValueError("a hidden source is not modelled on the real feeders")
        n, phases = self.n, self.meter_phases()
        S = np.zeros((len(p), 3*n), complex)
        for i, ph in enumerate(phases):
            for a in ph:
                S[:, 3*i+a] = 3*(p[:, i]+1j*q[:, i])/len(ph)
        v2 = np.asarray(v0, float)[:, None]**2-2*np.real(np.conj(S) @ self.coupling().T)
        v = np.sqrt(v2).reshape(len(p), n, 3)
        out = np.stack([v[:, i, list(ph)].mean(axis=1) for i, ph in enumerate(phases)], axis=1)
        I = np.conj(S)*np.tile(np.exp(1j*E.THETA), n)[None, :]
        loss = (np.conj(I)*(I @ self.coupling(False).T)).sum(axis=1)/3
        return out, (p+1j*q).sum(axis=1)+loss


def make_feeder(layout, seed, index=0, scale=LOAD_SCALE):
    """One evaluation of a real-feeder layout, arranged as make_main: its fixed network, the start day drawn for
    (seed, index) from the 20 days (8 days and a spare day must fit).
    Load variants (2026-12-07; the user: "Maybe use the load data in our main A/M cases"): layout + "A" (e.g. F397A) is
    the same network, start day and physics with each meter's profile drawn from the EDP dev pool as make_main draws an
    A case's (households, no near-empty meters); layout + "M" is its twin (the same profiles) with the microgrid PCC
    nodes (der mg_balanced) as the M cases. The start is the own-load case's, so the variants pair with it day by day."""
    base, variant = layout, ""
    if layout not in LAYOUTS and layout[-1:] in ("A", "M") and layout[:-1] in LAYOUTS:
        base, variant = layout[:-1], layout[-1]
    feeder = LAYOUTS[base]
    drop = E.spec(feeder)["drop"]
    kids, roots = structure(feeder)
    label = f"edp_feeder_{layout}_{index}"
    twin = (f"edp_feeder_{TWIN_OF[layout]}_{index}" if layout in TWIN_OF else
            f"edp_feeder_{base}A_{index}" if variant == "M" else "")
    key = zlib.crc32(f"{twin or label}|{seed}".encode())
    from ptid.runs.main_cases import pool_profiles
    n = sum(sum(k) for k in kids)
    lr = np.random.default_rng([SEED, 15, key])
    if variant:                                 # the start from the own-load case's stream, profiles from the variant's
        lr0 = np.random.default_rng([SEED, 15, zlib.crc32(f"edp_feeder_{base}_{index}|{seed}".encode())])
        pool = "dev"
        profiles = tuple(int(i) for i in lr.choice(pool_profiles(pool).shape[0], n, replace=False))
        lr = lr0
    elif E.FEEDERS[feeder].get("data") == "ieee":   # no profiles of its own: drawn from the EDP dev pool as make_main
        pool = "dev"
        profiles = tuple(int(i) for i in lr.choice(pool_profiles(pool).shape[0], n, replace=False))
    else:
        pool, profiles = f"feeder_{feeder}", tuple(range(n))
    hours = pool_profiles(pool).shape[1]
    days = (hours-1-(24*SPAN_DAYS+24))//24   # SPAN_DAYS and a spare day must fit
    start = 24*int(lr.integers(0, days+1))
    return FeederCase(kids=kids, roots=roots, label=label, seed=seed, profiles=profiles, pool=pool,
                      start=start, scale=scale, feeder=feeder, drop=drop, three_phase=True,
                      der="mg_balanced" if variant == "M" else DER_OF.get(layout, ""), twin=twin)


def feeder_profiles(pool):
    """main_cases.pool_profiles for a feeder's own customers (pool 'feeder_<name>')."""
    return E.profiles(pool[len("feeder_"):])


