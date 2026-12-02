"""Real customer load profiles of the Non-Synthetic European LV Test System (EDP, Spain; Koirala, Suarez-Ramon,
Mohamed, Arboleya, Int. J. Electr. Power Energy Syst. 118 (2020) 105712; data DOI 10.17632/685vgp64sm.1, CC BY 4.0).

Every customer has 20 days of hourly smart-meter readings (481 points, kW). This module reads the dataset's OpenDSS
text tables as data (nothing in the package is run), finds which transformer each customer is supplied from, and
writes one pool file:

    python -m topo.cases.edp            # outputs/topology_study/edp_profiles.npz

Transformers whose whole LV networks are the Stage M inputs of the earlier study are left out (PROTOCOL.md: not used
without the user's word). Only homes are kept: single-phase customers whose hourly peak is at most 6 kW and whose mean
is at least 0.05 kW (three-phase and larger customers are shops and the like). The remaining transformers are split into a
development pool and a test pool (alternating by transformer, so a customer is in one pool only).
"""
from __future__ import annotations
from pathlib import Path

import numpy as np

OUT = Path(__import__("os").environ.get("STANDALONE_DATA", Path(__file__).resolve().parents[2]/"data"))/"edp_profiles.npz"   # standalone/data (setup_data.py)


def load_pool(name, path=OUT):
    """(p_kw array customers x 481, transformer names) of pool 'dev' or 'test'."""
    z = np.load(path)
    keep = z["pool"] == name
    return z["p_kw"][keep], z["transformer"][keep]
