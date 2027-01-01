"""The development cases: small LV feeders with real customers, as homes (A) or as microgrids (M).

A feeder has children: a single home on its service cable, or a lateral with 2 to 5 homes, some with a split. Cabinets are
junctions that feed several children. A layout fixes the children, the cabinets and the cables; a seed and a draw pick the
customers, the days and every noise. An M layout is the twin of an A layout: the same feeder, customers and days, where a
customer is a microgrid with probability 0.6 (roof PV and a battery of 4 hours that keeps its own consumption)."""
from __future__ import annotations

from functools import cached_property
import zlib

import numpy as np

from ..identification.sets import canonical
from .simulator import Meters, power_flow
from .stored import customer_profiles, sun_profiles
from .units import BASE_KW, QUARTER, SEED

LOAD_SCALE = 3.                 # the recorded customers are flats (mean about 0.25 kW): times 3
FUSE_KW = 14.5                  # a home's main fuse and a microgrid's contracted import
POWER_FACTOR = (.90, .99)       # drawn for each meter and hour
TRUNK = (.016, .008)            # ohm: the transformer to the LV board
CABINET_R = .0025               # ohm: a cabinet's cable
DATA_HOURS = 192+24             # a case's streams are drawn for so many hours; later days have their own
PV_DAYS = (59, 304)             # days of the year from which the sun's window is drawn: March to October
MICROGRID_SHARE, PV_KWP, BATTERY_KW, BATTERY_HOURS = .6, (2., 4.), (3., 6.), 4.

# children, and the cabinets as (children behind it, the cabinet that feeds it or -1). network: the layout whose children and
# cables it has; twin: the A layout whose customers, days and noise an M layout has; homes_on_board: single homes are
# connected to the LV board, the cabinets feed laterals only.
LAYOUTS = {
    "A1": dict(children=16, cabinets=((12, -1),)),
    "A2s": dict(children=20, cabinets=((15, -1), (8, 0))),
    "A2s2": dict(children=20, cabinets=((15, -1), (10, 0)), network="A2s"),
    "A2p": dict(children=20, cabinets=((8, -1), (7, -1))),
    "N0": dict(children=16, cabinets=()),
    "A1b": dict(children=16, cabinets=((12, -1),), network="A1", homes_on_board=True),
    "A2s3": dict(children=20, cabinets=((15, -1), (10, 0)), network="A2s", homes_on_board=True),
    "A2p2": dict(children=20, cabinets=((8, -1), (7, -1)), network="A2p", homes_on_board=True),
    "M1": dict(children=16, cabinets=((12, -1),), network="A1", twin="A1"),
    "M2s": dict(children=20, cabinets=((15, -1), (10, 0)), network="A2s", twin="A2s2"),
    "M2p": dict(children=20, cabinets=((8, -1), (7, -1)), network="A2p", twin="A2p"),
    "M0": dict(children=16, cabinets=(), network="N0", twin="N0")}
RESERVED_SEEDS = (93, 94)      # kept for an independent confirmation: refused here until it is registered
EVALUATED = ("A1", "A2s2", "A2p", "N0", "M1", "M2s", "M2p", "M0")           # the paper's 96 cases: with draws 0, 1 and seeds 81-86


def later_days(key, hours):
    """The streams of the days after DATA_HOURS: a longer case keeps the first days' data."""
    return [np.random.default_rng([*key, 1, d]) for d in range(max(0, -(-(hours-DATA_HOURS)//24)))]


def draw_children(count, key):
    """[the homes of each child]: (1,) a single home, (3,) or (4,) a lateral, (3, 1) or (3, 2) a lateral with a split."""
    rng = np.random.default_rng([SEED, 11, key])
    out = []
    for _ in range(count):
        u = rng.random()
        out.append((1,) if u < .15 else (int(rng.integers(3, 5)),) if u < .15+.55 else (3, int(rng.integers(1, 3))))
    return out


class Microgrids:
    """The PCC nodes with PV and a battery: who has one, the sizes, the net power before the battery and the battery's control
    (it takes the surplus, feeds the load, and never lets its charging pass the contracted import)."""
    import_kw = FUSE_KW

    def __init__(self, key, gross_kw, size=1.):
        """gross_kw: the loads, quarter-hours x meters; size: a factor on each customer's equipment (the real feeders')."""
        T, n = gross_kw.shape
        rng = np.random.default_rng([SEED, 17, key])
        self.is_mg = rng.random(n) < MICROGRID_SHARE
        kwp = np.where(self.is_mg, rng.uniform(*PV_KWP, n), 0.)
        roof = rng.choice(3, n, p=(.25, .5, .25))
        kw = np.where(self.is_mg, rng.uniform(*BATTERY_KW, n), 0.)
        self.kw, self.kwh, kwp = size*kw, size*(kw*BATTERY_HOURS), size*kwp
        rng = np.random.default_rng([SEED, 18, key])
        day = int(rng.integers(PV_DAYS[0], PV_DAYS[1]-DATA_HOURS//24))
        sun = np.repeat(sun_profiles()[roof][:, 24*day:24*day+T//4].T, 4, axis=0)
        self.before = gross_kw-sun*kwp[None, :]*np.clip(1+.05*rng.normal(size=gross_kw.shape), 0., None)

    def control(self, net, charge):
        """The battery's own power (kW, + charging) at a net power before it and a charge (kWh)."""
        want = np.where(net < 0, np.minimum(-net, self.kw), -np.minimum(np.clip(net, 0., None), self.kw))
        b = np.clip(want, -charge/QUARTER, (self.kwh-charge)/QUARTER)
        return np.minimum(b, np.maximum(self.import_kw-net, 0.))

    def ordered(self, net, with_order, without, order):
        """A quarter-hour with an accepted order (kW, + more consumption) next to the same one without it. The battery adds the
        order to what it would have done, within its power, its charge and the contracted import. Returns (net power, charge,
        battery power) with the order, then (net power, charge) without."""
        own = self.control(net, without)
        low = np.maximum(-self.kw, -with_order/QUARTER)
        b = np.clip(own+order, low, np.minimum(self.kw, (self.kwh-with_order)/QUARTER))
        b = np.maximum(np.minimum(b, np.maximum(self.import_kw-net, own)), low)
        return (net+b, with_order+QUARTER*b, b), (net+own, without+QUARTER*own)

    def run(self, slots):
        """(net power, charge afterwards) over the first `slots` quarter-hours without any order, from half charge."""
        charge, out = self.kwh/2, np.zeros((slots, len(self.kw)))
        for t in range(slots):
            b = self.control(self.before[t], charge)
            out[t], charge = self.before[t]+b, charge+QUARTER*b
        return out, charge


class Case:
    """One case: a layout, a seed and a draw, `hours` long (one more day is simulated than `hours`, as the runs had it)."""
    v_noise = 5e-4

    def __init__(self, layout, seed, draw=0, hours=192, pool="dev"):
        if seed in RESERVED_SEEDS:
            raise ValueError(f"seed {seed} is reserved for the confirmation")
        spec = LAYOUTS[layout]
        self.layout, self.seed, self.draw, self.hours, self.pool = layout, seed, draw, hours, pool
        self.network_key = zlib.crc32(f"main|{spec.get('network', layout)}".encode())
        self.children = draw_children(spec["children"], self.network_key)
        self.n = sum(map(sum, self.children))
        order = [int(j) for j in np.random.default_rng([SEED, 13, self.network_key]).permutation(spec["children"])]
        if spec.get("homes_on_board"):
            order = sorted(order, key=lambda j: self.children[j] == (1,))
        self.cabinets = []                                          # (children behind it, the cabinet that feeds it or -1)
        for size, parent in spec["cabinets"]:
            inside = order if parent < 0 else [j for j in order if j in self.cabinets[parent][0]]
            taken = {j for c, p in self.cabinets if p == parent for j in c}
            self.cabinets.append((tuple(sorted([j for j in inside if j not in taken][:size])), parent))
        self.label = f"edp_{pool}_{layout}_{draw}"
        self.name = f"main_{self.label}_n{self.n}_s{seed}"
        twin = f"edp_{pool}_{spec['twin']}_{draw}" if "twin" in spec else ""
        self.key = zlib.crc32(f"{twin or self.label}|{seed}".encode())
        rng, have = np.random.default_rng([SEED, 15, self.key]), customer_profiles(pool)
        self.customers = rng.choice(have.shape[0], self.n, replace=False)
        self.start = 24*int(rng.integers(0, (have.shape[1]-1-DATA_HOURS)//24+1))
        self.has_microgrids = "twin" in spec

    # ------------------------------------------------------------------ the truth
    @cached_property
    def child_meters(self):
        out, i = [], 0
        for k in self.children:
            out.append(tuple(range(i, i+sum(k))))
            i += sum(k)
        return out

    @cached_property
    def cabinet_lines(self):
        """The true junction lines: the customers behind each cabinet."""
        return [tuple(sorted(i for j in inside for i in self.child_meters[j])) for inside, _ in self.cabinets]

    @cached_property
    def true_lines(self):
        """Every line behind which there are two or more customers: the laterals, their splits, the cabinets."""
        km = self.child_meters
        splits = [m[:k[0]] for k, m in zip(self.children, km) if len(k) == 2]
        return canonical([*(m for m in km if len(m) >= 2), *splits, *self.cabinet_lines])

    # ------------------------------------------------------------------ the network
    def feeding_bus(self, j):
        """The bus that child j hangs from: its innermost cabinet, or the LV board (bus 1)."""
        inside = [k for k, (kids, _) in enumerate(self.cabinets) if j in kids]
        return 200+min(inside, key=lambda k: len(self.cabinets[k][0])) if inside else 1

    @cached_property
    def edges(self):
        """[(from bus, to bus, r, x)]; the meters are the buses 1000, 1001, ..."""
        rng = np.random.default_rng([SEED, 12, self.network_key])
        edges = [(0, 1, *TRUNK)]
        edge = lambda a, b, r: edges.append((a, b, float(r), float(.4*r)))
        for k, (_, parent) in enumerate(self.cabinets):
            edge(1 if parent < 0 else 200+parent, 200+k, CABINET_R)
        for j, (kind, meters) in enumerate(zip(self.children, self.child_meters)):
            lateral, split = rng.uniform(.03, .05), rng.uniform(.035, .05)
            service = rng.uniform(.015, .025, len(meters))
            if kind == (1,):
                edge(self.feeding_bus(j), 1000+meters[0], service[0])
                continue
            edge(self.feeding_bus(j), 100+j, lateral)
            behind_split = kind[0] if len(kind) == 2 else 0
            if behind_split:
                edge(100+j, 300+j, split)
            for t, i in enumerate(meters):
                edge(300+j if t < behind_split else 100+j, 1000+i, service[t])
        return edges

    def voltages(self, p, q, v0):
        return power_flow(self.edges, range(1000, 1000+self.n), p, q, v0)

    def meters(self):
        return Meters(self.n, [SEED, self.seed, len(self.children), 0], self.seed, self.v_noise)

    # ------------------------------------------------------------------ the loads
    @cached_property
    def demand(self):
        """(the loads' P in pu, the PCC voltage), quarter-hours x meters."""
        H = self.hours+24
        x = customer_profiles(self.pool)[self.customers][:, self.start:self.start+H].T*LOAD_SCALE
        key = [SEED, 14, self.key]
        rng = np.random.default_rng(key)
        e, z = rng.normal(size=(4*DATA_HOURS, self.n)), rng.normal(size=DATA_HOURS)
        for day in later_days(key, H):
            e, z = np.vstack([e, day.normal(size=(96, self.n))]), np.concatenate([z, day.normal(size=24)])
        p = np.minimum(np.repeat(x, 4, axis=0)*np.clip(1+.04*e[:4*H], .5, 1.5), FUSE_KW)/BASE_KW
        t = np.arange(4*H)
        return p, 1.02+.002*np.sin(2*np.pi*(t/96-.3))+.001*z[:H].repeat(4)

    @cached_property
    def tangent(self):
        """Q per P of each load and hour, in quarter-hours."""
        H, key = self.hours+24, [SEED, 20, self.key]
        u = np.random.default_rng(key).uniform(*POWER_FACTOR, size=(DATA_HOURS, self.n))
        for day in later_days(key, H):
            u = np.vstack([u, day.uniform(*POWER_FACTOR, size=(24, self.n))])
        return np.tan(np.arccos(u[:H])).repeat(4, axis=0)

    @cached_property
    def microgrids(self):
        return Microgrids(self.key, self.demand[0]*BASE_KW) if self.has_microgrids else None

    def loads(self):
        """P, Q (pu, quarter-hours x meters) and the PCC voltage without any order. A microgrid's P is its net power, its Q its
        loads' (the inverters run at unity power factor)."""
        p, v0 = self.demand
        net = self.microgrids.run(len(p))[0]/BASE_KW if self.has_microgrids else p
        return net, p*self.tangent, v0


def case_of(name, hours=192):
    """The case of a stored row: 'main_edp_dev_A1_0_n52_s81', or of a real feeder 'main_edp_feeder_F34S3M_0_n51_s81'."""
    _, _, pool, layout, draw, _, seed = name.split("_")
    if pool == "feeder":
        from .real_feeders import RealFeeder
        case = RealFeeder(layout, int(seed[1:]), int(draw), hours)
    else:
        case = Case(layout, int(seed[1:]), int(draw), hours, pool)
    if case.name != name:
        raise ValueError(f"{name} is not a case of this code: {case.name}")
    return case
