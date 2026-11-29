"""Real customer load profiles of the Non-Synthetic European LV Test System (EDP, Spain; Koirala, Suarez-Ramon,
Mohamed, Arboleya, Int. J. Electr. Power Energy Syst. 118 (2020) 105712; data DOI 10.17632/685vgp64sm.1, CC BY 4.0).

Every customer has 20 days of hourly smart-meter readings (481 points, kW). This module reads the dataset's OpenDSS
text tables as data (nothing in the package is run), finds which transformer each customer is supplied from, and
writes one pool file:

    python -m ptid.cases.edp            # outputs/topology_study/edp_profiles.npz

Transformers whose whole LV networks are the Stage M inputs of the earlier study are left out (PROTOCOL.md: not used
without the user's word). Only homes are kept: single-phase customers whose hourly peak is at most 6 kW and whose mean
is at least 0.05 kW (three-phase and larger customers are shops and the like). The remaining transformers are split into a
development pool and a test pool (alternating by transformer, so a customer is in one pool only).
"""
from __future__ import annotations

import collections
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
DATASET = ROOT/"data"/"nonsynthetic_eu_lv_20261123"
RUN = DATASET/"extracted"/"Sim_files_190128_OK_V0"/"RunDss"
OUT = ROOT/"outputs"/"topology_study"/"edp_profiles.npz"
LINE = re.compile(r"New Line\.(\S+)\s+Bus1=([^.\s]+)\S*\s+Bus2=([^.\s]+)", re.I)


def stage_m_transformers():
    """The transformers whose whole LV networks are Stage M inputs (the *_all files of the earlier conversion)."""
    return {f.stem.split("_")[1].upper() for f in (DATASET/"loads").glob("*_all.npz")}


def customers_by_transformer():
    """{transformer name: [(profile file name, three-phase)]}: every customer reachable from the transformer's LV bus
    through closed lines and fuses (lines commented out in the tables are open and not followed)."""
    adj = collections.defaultdict(list)
    for name in ("Line_indexed_check.txt", "fuse_indexed.txt"):
        for raw in (RUN/name).read_text(errors="replace").splitlines():
            s = raw.strip()
            if not s or s.startswith("!"):
                continue
            m = LINE.search(s)
            if m:
                adj[m.group(2)].append(m.group(3))
                adj[m.group(3)].append(m.group(2))
    tx = {}
    for raw in (RUN/"Transformer_ind.txt").read_text().splitlines():
        m = re.search(r"Transformer\.(\S+).*?Buses=\[\S+\s+([^.\]\s]+)", raw)
        if m:
            tx[m.group(2)] = m.group(1).upper()
    shapes = {}
    for raw in (RUN/"Loadshape.txt").read_text().splitlines():
        m = re.search(r"Loadshape\.(\S+).*?file=([^)]+)\)", raw, re.I)
        if m:
            shapes[m.group(1).lower()] = re.split(r"[\\/]", m.group(2).strip())[-1]
    at = collections.defaultdict(list)
    for raw in (RUN/"Load_indexed.txt").read_text().splitlines():
        m = re.search(r"Load\.\S+.*?Bus1=([^.\s]+)(\S*).*?daily=(\S+)", raw, re.I)
        if m:
            at[m.group(1)].append((shapes[m.group(3).lower()], m.group(2).count(".") >= 4))
    out = {}
    for lv, name in tx.items():
        seen, todo = {lv}, [lv]
        while todo:
            u = todo.pop()
            for v in adj[u]:
                if v not in seen and v not in tx:
                    seen.add(v)
                    todo.append(v)
        out[name] = [s for b in sorted(seen) for s in at.get(b, [])]
    return out


def build(out=OUT, min_mean_kw=.05, max_peak_kw=6.):
    reserved = stage_m_transformers()
    groups = customers_by_transformer()
    free = sorted(t for t in groups if t not in reserved and groups[t])
    p, owner = [], []
    for t in free:
        for shape, three_phase in groups[t]:
            if three_phase:
                continue
            x = np.loadtxt(RUN/"day_20_profile"/shape)
            if x.mean() >= min_mean_kw and x.max() <= max_peak_kw and x.std() > 0:
                p.append(x)
                owner.append(t)
    p, owner = np.array(p), np.array(owner)
    test = {t for k, t in enumerate(free) if k % 2 == 1}          # alternate transformers between the two pools
    pool = np.array(["test" if t in test else "dev" for t in owner])
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, p_kw=p, transformer=owner, pool=pool, reserved=np.array(sorted(reserved)))
    for name in ("dev", "test"):
        x = p[pool == name]
        print(f"{name}: {len(x)} customers from {len(set(owner[pool == name]))} transformers; mean {x.mean():.3f} kW, "
              f"hourly std per customer (median) {np.median(x.std(axis=1)):.3f} kW, peak (median) "
              f"{np.median(x.max(axis=1)):.2f} kW")
    print(f"left out: {len(reserved)} Stage M transformers; written {out}")
    return out


def load_pool(name, path=OUT):
    """(p_kw array customers x 481, transformer names) of pool 'dev' or 'test'."""
    z = np.load(path)
    keep = z["pool"] == name
    return z["p_kw"][keep], z["transformer"][keep]


if __name__ == "__main__":
    build()
