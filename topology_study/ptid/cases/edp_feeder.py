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

# the reduced tree of each feeder: PCC bus, the bus where the first junction sits, the loaded buses with the junction
# feeding each, and the root lines (child buses inside, from bus, to bus, parent root index or -1)
FEEDERS = {"39_7": dict(pcc="39", head="39_7", cabinet="1035",
                        kids=(("1036", "1035"), ("1034", "1032"), ("1033", "1031"), ("1030", "1031")),
                        roots=(((1, 2, 3), "1035", "1032", -1), ((2, 3), "1032", "1031", 0)))}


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
def tree(name="39_7"):
    """The feeder below its head: {bus: (parent, (phase r, phase x, neutral r, neutral x) ohm of the element)}, with
    the PCC -> head element under the head."""
    spec = FEEDERS[name]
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
    out = {spec["head"]: (spec["pcc"], next(z for b, z in adj[spec["pcc"]] if b == spec["head"]))}
    todo = [spec["head"]]
    while todo:
        u = todo.pop()
        for v, z in adj[u]:
            if v not in out and v != spec["pcc"]:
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


@lru_cache(maxsize=None)
def customers(name="39_7"):
    """The feeder's customers in meter order (kid by kid, then by load name): (load, bus, phases (0-2), profile file)."""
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
    return tuple(c for bus, _ in FEEDERS[name]["kids"] for c in sorted(at[bus]))


@lru_cache(maxsize=None)
def profiles(name="39_7"):
    """Hourly kW of the feeder's customers (meters x 481), as the dataset's files hold them."""
    return np.array([np.loadtxt(RUN/"day_20_profile"/f) for *_, f in customers(name)])


def check(name="39_7"):
    """The reduced tree in FEEDERS against the dataset: every loaded bus and junction where FEEDERS puts it."""
    t, spec = tree(name), FEEDERS[name]
    n_at = collections.Counter(c[1] for c in customers(name))
    kids = collections.defaultdict(list)
    for b, (p, _) in t.items():
        kids[p].append(b)
    down = {}

    def count(b):
        down[b] = n_at.get(b, 0)+sum(count(c) for c in kids[b])
        return down[b]
    count(spec["head"])
    junctions = {b for b in t if sum(1 for c in kids[b] if down[c]) >= 2}
    loaded = {b for b in t if n_at.get(b)}
    assert loaded == {k for k, _ in spec["kids"]}, loaded
    assert junctions == {j for _, j in spec["kids"]}, junctions
    assert not loaded & junctions
    for k, j in spec["kids"]:
        path(name, j, k)                         # raises if j is not above k
    return dict(buses=len(t)+1, customers=sum(n_at.values()), junctions=sorted(junctions), loaded=sorted(loaded))
