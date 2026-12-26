"""One real EDP feeder as a case: feeder 39_7 of transformer TD400895 (Non-Synthetic European LV Test System; Koirala,
Suarez-Ramon, Mohamed, Arboleya, Int. J. Electr. Power Energy Syst. 118 (2020) 105712; data DOI 10.17632/685vgp64sm.1,
CC BY 4.0). The dataset's OpenDSS tables are read as data; nothing in the package is run.

What comes from the dataset: the feeder's tree (26 buses with bus 39, 25 elements), its line codes and lengths, the 68
customers, their phase connections (23 on phase 1, 22 on 2, 17 on 3, six three-phase) and their own hourly profiles
(481 hours, kW). Reduced as in the case note (root, loaded buses, junctions with two or more loaded child branches):

    39 (transformer LV bus, the PCC)
    `-- 1035
        |-- 1036   15 meters
        `-- 1032   (1035 -> 1032: 18.248 m, 3.832 milliohm a conductor)
            |-- 1034   18 meters
            `-- 1031   (1032 -> 1031: 8.929 m, 1.875 milliohm a conductor)
                |-- 1033   22 meters
                `-- 1030   13 meters (1031 -> 1037 -> 1030, unloaded 1037 collapsed)

Added assumptions (the user, 2026-12-06), each labelled:
  services       the dataset hangs every load on its bus. Here each meter has its own service cable, loop resistance
                 drawn uniform 0.015-0.025 ohm (as the main cases' services), x = 0.4 r, half of it in the phase
                 conductor and half in the neutral (a three-phase service: each conductor half the drawn value).
  power factor   the dataset fixes 0.95, so Q would be P times a constant. Here each meter's power factor is drawn per
                 hour, uniform 0.90-0.99 inductive (Karunarathne et al., IEEE TPWRS 40(3) 2025, synthetic network).
  physics        three-phase four-wire LinDistFlow: squared phase-to-neutral voltages, lossless, phase voltages 1 pu
                 and 120 degrees apart in the linearization; the neutral carries the return of the phase currents and is
                 grounded only at the transformer (the dataset grounds it there through 5 ohm). The line codes are
                 diagonal (no mutual impedance between conductors), so the phases are coupled through the shared
                 neutral only.
  three-phase customers  one meter: its total P and Q and the mean of its three phase-to-neutral voltage
                 magnitudes; its load split equally over the phases, as the dataset's model does.
No 3 milliohm floor: the truth holds every line of the reduced tree.
"""
from __future__ import annotations

import collections
import re
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
RUN = ROOT/"data"/"nonsynthetic_eu_lv_20261123"/"extracted"/"Sim_files_190128_OK_V0"/"RunDss"
ELEMENT = re.compile(r"New Line\.(\S+)\s+Bus1=([^.\s]+)\S*\s+Bus2=([^.\s]+)\S*.*?Linecode=(\S+)\s+Length=(\S+)\s+"
                     r"Units=(\S+)", re.I)
THETA = np.deg2rad([0., -120., 120.])          # phase angles of phases 1, 2, 3

# each feeder: the transformer's LV bus (the PCC) and the feeder's first bus. The reduced tree is derived (`spec`).
FEEDERS = {"39_7": dict(pcc="39", head="39_7"),          # TD400895 feeder51 (the case note's feeder)
           "37_1": dict(pcc="37", head="37_1"),          # TD006563 feeder34: like A2s (two cabinet lines in series)
           "47_1": dict(pcc="47", head="47_1"),          # TD009183 feeder95: like A2p (two side by side)
           "45_1": dict(pcc="45", head="45_1"),          # TD008656 feeder83: like A1 (one cabinet line)
           "ieee": dict(pcc="1", head="2", data="ieee")}  # IEEE European LV Test Feeder (55 single-phase customers)
# The IEEE European LV Test Feeder (IEEE PES Distribution System Analysis Subcommittee, 2015; CSV tables downloaded
# 2026-12-06 from the dss-extensions mirror of the OpenDSS repository, gitignored). Its line codes are sequence values
# (R1, X1, R0, X0); a transposed three-phase line with the neutral Kron-reduced has Zabc = z1 I + Zm 1 1^T with
# Zm = (z0 - z1)/3, the same form as the four-wire diagonal codes with z_neutral := Zm. Its customers' service cables
# are lines of the tables, so no services are added; it has no hourly profiles of its own (the EDP pool's are drawn).
IEEE = ROOT/"data"/"ieee_eu_lv_20261206"
DROP_BELOW = 1e-3          # ohm a conductor: a line this short is dropped (the user, 2026-12-06, for 39_7's 1 m cables)
# 39_7 as the case note draws it, for the check of the derivation
NOTE_39_7 = dict(cabinet="1035", kids=(("1036", "1035"), ("1034", "1032"), ("1033", "1031"), ("1030", "1031")),
                 roots=(((1, 2, 3), "1035", "1032", -1), ((2, 3), "1032", "1031", 0)))


def _lines(name):
    return [s.strip() for s in (RUN/name).read_text(errors="replace").splitlines()
            if s.strip() and not s.strip().startswith("!")]


@lru_cache(maxsize=None)
def linecodes():
    """{code: (phase r, phase x, neutral r, neutral x) ohm/km}; every code's matrices must be diagonal."""
    out, text = {}, "\n".join(_lines("linecode.txt"))
    for block in re.split(r"(?=New LineCode\.)", text, flags=re.I):
        m = re.match(r"New LineCode\.(\S+).*?rmatrix\s*=\s*\[([^\]]*)\].*?xmatrix\s*=\s*\[([^\]]*)\]", block,
                     re.I | re.S)
        if not m:
            continue
        rows = lambda s: [[float(v) for v in r.split()] for r in s.split("|")]
        R, X = rows(m.group(2)), rows(m.group(3))
        if any(v for M in (R, X) for row in M for v in row[:-1]):
            raise ValueError(f"line code {m.group(1)} has mutual terms; the model assumes none")
        out[m.group(1)] = (R[0][-1], X[0][-1], R[-1][-1], X[-1][-1])
    return out


@lru_cache(maxsize=None)
def transformer_buses():
    """The LV buses of every transformer (a feeder's trace stops at them)."""
    out = set()
    for s in _lines("Transformer_ind.txt"):
        m = re.search(r"Transformer\.(\S+).*?Buses=\[\S+\s+([^.\]\s]+)", s)
        if m:
            out.add(m.group(2))
    return out


@lru_cache(maxsize=None)
def tree(name="39_7"):
    """The feeder below its head: {bus: (parent, (phase r, phase x, neutral r, neutral x) ohm of the element)}, with
    the PCC -> head element under the head."""
    spec = FEEDERS[name]
    if spec.get("data") == "ieee":
        return _ieee_tree(spec["pcc"], spec["head"])
    adj = collections.defaultdict(list)
    for file in ("Line_indexed_check.txt", "fuse_indexed.txt"):
        for s in _lines(file):
            m = ELEMENT.search(s)
            if m:
                if m.group(6).lower() != "m":
                    raise ValueError(f"unexpected units in {s}")
                z = tuple(v*float(m.group(5))/1000. for v in linecodes()[m.group(4)])
                adj[m.group(2)].append((m.group(3), z))
                adj[m.group(3)].append((m.group(2), z))
    stop = transformer_buses()
    out = {spec["head"]: (spec["pcc"], next(z for b, z in adj[spec["pcc"]] if b == spec["head"]))}
    todo = [spec["head"]]
    while todo:
        u = todo.pop()
        for v, z in adj[u]:
            if v not in out and v != spec["pcc"] and v not in stop:
                out[v] = (u, z)
                todo.append(v)
    return out


def _csv(name, skip):
    import csv
    with (IEEE/name).open(newline="") as fh:
        rows = list(csv.reader(fh))[skip:]
    head = [h.strip() for h in rows[0]]
    return [dict(zip(head, (v.strip() for v in r))) for r in rows[1:] if r and r[0].strip()]


@lru_cache(maxsize=None)
def _ieee_tree(pcc, head):
    """tree() for the IEEE feeder: z = (r1, x1, (r0 - r1)/3, (x0 - x1)/3) ohm per element."""
    codes = {}
    for c in _csv("LineCodes.csv", 1):
        if c["Units"] != "km":
            raise ValueError(c)
        r1, x1, r0, x0 = (float(c[k]) for k in ("R1", "X1", "R0", "X0"))
        codes[c["Name"]] = (r1, x1, (r0-r1)/3, (x0-x1)/3)
    adj = collections.defaultdict(list)
    for e in _csv("Lines.csv", 1):
        if e["Units"] != "m" or e["Phases"] != "ABC":
            raise ValueError(e)
        z = tuple(v*float(e["Length"])/1000. for v in codes[e["LineCode"]])
        adj[e["Bus1"]].append((e["Bus2"], z))
        adj[e["Bus2"]].append((e["Bus1"], z))
    out = {head: (pcc, next(z for b, z in adj[pcc] if b == head))}
    todo = [head]
    while todo:
        u = todo.pop()
        for v, z in adj[u]:
            if v not in out and v != pcc:
                out[v] = (u, z)
                todo.append(v)
    return out


def path(name, a, b):
    """Sum of the element impedances from bus a down to bus b (a an ancestor of b)."""
    t, z, at = tree(name), np.zeros(4), b
    while at != a:
        parent, e = t[at]
        z, at = z+np.asarray(e), parent
    return tuple(float(v) for v in z)


def _data(name):
    return FEEDERS[name].get("data", "edp")


SCREEN_HOURS, SCREEN_KW = 120, .05      # the screened feeders' eligibility (2026-12-26): mean demand of the record's first
#                                         five days at least 0.05 kW, the rule of the development pool (cases.edp.build)


@lru_cache(maxsize=None)
def feeder_loads(name):
    """loads_at's customers of this feeder. A feeder registered with screen=True (a screened copy of an EDP feeder,
    runs.screened_case) keeps only the customers with a mean of at least SCREEN_KW over the record's first SCREEN_HOURS
    hours, as recorded (before any load scale, meter error, PV or battery); `spec` then derives its tree from the
    customers left, so an unloaded spur goes and an unloaded series path is one line. Only this feeder's files are read."""
    at = loads_at(_data(name))
    if not FEEDERS[name].get("screen"):
        return at
    keep = lambda c: np.loadtxt(RUN/"day_20_profile"/c[3])[:SCREEN_HOURS].mean() >= SCREEN_KW
    at = {b: [c for c in at[b] if keep(c)] for b in tree(name) if b in at}
    return {b: v for b, v in at.items() if v}


@lru_cache(maxsize=None)
def loads_at(data="edp"):
    """{bus: [(load, bus, phases (0-2), profile file)]} over the whole dataset (IEEE: the load shape's name)."""
    if data == "ieee":
        at = collections.defaultdict(list)
        for c in _csv("Loads.csv", 2):
            if c["numPhases"] != "1" or c["Connection"] != "wye":
                raise ValueError(c)
            at[c["Bus"]].append((c["Name"], c["Bus"], ("ABC".index(c["phases"]),), c["Yearly"]))
        return {b: sorted(v) for b, v in at.items()}
    shapes = {}
    for s in _lines("Loadshape.txt"):
        m = re.search(r"Loadshape\.(\S+).*?file=([^)]+)\)", s, re.I)
        if m:
            shapes[m.group(1).lower()] = re.split(r"[\\/]", m.group(2).strip())[-1]
    at = collections.defaultdict(list)
    for s in _lines("Load_indexed.txt"):
        m = re.search(r"Load\.(\S+).*?Bus1=([^.\s]+)(\S*).*?daily=(\S+)", s, re.I)
        if m:
            phases = tuple(int(c)-1 for c in m.group(3).split(".") if c and c != "4")
            at[m.group(2)].append((m.group(1), m.group(2), phases, shapes[m.group(4).lower()]))
    return {b: sorted(v) for b, v in at.items()}


@lru_cache(maxsize=None)
def spec(name="39_7"):
    """The feeder's reduced tree in main_cases.Case's terms, derived from the tables. Kept buses: loaded buses and
    junctions with two or more loaded branches (unloaded series paths summed, unloaded spurs left out).
      cabinet  the first kept bus below the head (every customer behind it; PCC -> cabinet is the trunk);
      kids     the loaded buses as (bus, junction): a leaf hangs from its kept parent; a loaded junction's own meters
               from itself (no cable); in depth-first order, at each bus leaves first, then by the next bus's name;
      roots    every kept junction below the cabinet as (kid indices inside, from bus, to bus, parent root or -1),
               parents first;
      drop     the kids whose cable from the junction is shorter than DROP_BELOW (their meters at the junction);
               roots shorter than DROP_BELOW are merged into their parent (left out).
    Plus pcc and head. A registered feeder's own `drop_below` replaces DROP_BELOW."""
    t, at = tree(name), feeder_loads(name)
    below = FEEDERS[name].get("drop_below", DROP_BELOW)
    head = FEEDERS[name]["head"]
    ch = collections.defaultdict(list)
    for b, (p, _) in t.items():
        if b != head:
            ch[p].append(b)
    down = {}

    def count(b):
        down[b] = len(at.get(b, ()))+sum(count(c) for c in ch[b])
        return down[b]
    count(head)
    keep = {b for b in t if at.get(b) or sum(1 for c in ch[b] if down[c]) >= 2}
    cab = head
    while cab not in keep:
        cab = next(c for c in ch[cab] if down[c])

    def reach(b):                                   # the kept bus a branch leads to
        while b not in keep:
            b = next(c for c in ch[b] if down[c])
        return b
    kids, roots = [], []
    branches = lambda b: sorted((c for c in ch[b] if down[c]), key=lambda c: (reach(c) in internal_of, c))
    internal_of = {b for b in keep if any(down[c] for c in ch[b])}

    def visit(b, junction, root):
        """b a kept bus fed from the kept bus `junction`; root the index of the deepest kept root above b."""
        if b in internal_of and b != cab:
            r = path(name, junction, b)[0]
            if r >= below:
                roots.append([[], junction, b, root])
                root = len(roots)-1
        if at.get(b):
            kids.append((b, b if b in internal_of else junction))
            for k in _chain(roots, root):
                roots[k][0].append(len(kids)-1)
        for c in branches(b):
            visit(reach(c), b, root)
    visit(cab, cab, -1)
    drop = tuple(b for b, j in kids if path(name, j, b)[0] < below)
    return dict(pcc=FEEDERS[name]["pcc"], head=head, cabinet=cab, kids=tuple(kids),
                roots=tuple((tuple(r[0]), r[1], r[2], r[3]) for r in roots), drop=drop)


def _chain(roots, k):
    while k >= 0:
        yield k
        k = roots[k][3]


@lru_cache(maxsize=None)
def customers(name="39_7"):
    """The feeder's customers in meter order (kid by kid, then by load name): (load, bus, phases (0-2), profile file)."""
    at = feeder_loads(name)
    return tuple(c for bus, _ in spec(name)["kids"] for c in at[bus])


@lru_cache(maxsize=None)
def profiles(name="39_7"):
    """Hourly kW of the feeder's customers (meters x 481), as the dataset's files hold them."""
    if _data(name) != "edp":
        raise ValueError(f"{name} has no hourly profiles of its own")
    return np.array([np.loadtxt(RUN/"day_20_profile"/f) for *_, f in customers(name)])


def check(name="39_7"):
    """The derived tree: buses, customers, and its group lines (customers below, milliohm); for 39_7 also against the
    case note's drawing."""
    t, sp = tree(name), spec(name)
    if name == "39_7":
        assert sp["cabinet"] == NOTE_39_7["cabinet"] and sp["kids"] == NOTE_39_7["kids"], sp
        assert sp["roots"] == NOTE_39_7["roots"], sp["roots"]
        assert sp["drop"] == ("1036", "1034", "1033"), sp["drop"]
    size = collections.Counter(c[1] for c in customers(name))
    lines = [(sum(size[sp["kids"][j][0]] for j in inside), round(1e3*path(name, a, b)[0], 3))
             for inside, a, b, _ in sp["roots"]]
    lines += [(size[b], round(1e3*path(name, j, b)[0], 3)) for b, j in sp["kids"] if b not in sp["drop"] and size[b] > 1]
    return dict(buses=len(t)+1, customers=sum(size.values()), cabinet=sp["cabinet"], kids=len(sp["kids"]),
                group_lines=sorted(lines, reverse=True), dropped=sp["drop"])
