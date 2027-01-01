"""The input files: the customers' hourly profiles and the sun. Everything else of a case is drawn from its own streams."""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import re

import numpy as np

ROOT = Path(__file__).resolve().parents[4]
PROFILES = ROOT/"outputs"/"topology_study"/"edp_profiles.npz"
SUN = ROOT/"data_external"/"pvgis_oviedo_2019"


@lru_cache(maxsize=2)
def customer_profiles(pool):
    """Hourly kW of the EDP customers of a pool ('dev': the development customers), customers x hours."""
    z = np.load(PROFILES)
    return z["p_kw"][z["pool"] == pool]


@lru_cache(maxsize=1)
def sun_profiles():
    """Output per kWp of roofs to the east, south and west, hour by hour of 2019 in local time (PVGIS, Oviedo)."""
    out = np.zeros((3, 8760))
    summer = (24*89+1, 24*299+1)
    for j, name in enumerate(("east", "south", "west")):
        rows = [r for r in (SUN/f"{name}.csv").read_text().splitlines() if re.match(r"\d{8}:\d{4},", r)]
        w = np.array([float(r.split(",")[1]) for r in rows])/1000.
        if len(w) != 8760:
            raise ValueError(f"{name}: {len(w)} hours")
        for k in range(8760):
            local = k+1+(summer[0] <= k < summer[1])
            if local < 8760:
                out[j, local] = w[k]
    return out
