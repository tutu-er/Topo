"""The input data's fingerprint (2026-12-19 audit): the md5 of every file the cases read, checked against the files the
study used (EXPECTED) by setup_data.py, written to data/MANIFEST.json, recorded in every row and part of run_all's
reuse key, so a row made from other data is never reused or mistaken for the study's."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE/"data"
EXPECTED = {                      # the study's files (outputs/topology_study/edp_profiles.npz, data_external/pvgis_...)
    "edp_profiles.npz": "5dc6d7990b87e702aeb9c22343737b39",
    "pvgis_oviedo_2019/east.csv": "989fd37c8c118728bab10b978be80a84",
    "pvgis_oviedo_2019/south.csv": "ab6aef678a1cfca5166bdd260af201b6",
    "pvgis_oviedo_2019/west.csv": "1319cf34422c5e73551c7c84f6b6d459",
}


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def files(data=DATA):
    return {k: md5(data/k) if (data/k).is_file() else None for k in EXPECTED}


def check(data=DATA):
    """The problems with the data in `data` (empty: every file present and the study's)."""
    have = files(data)
    return [f"{k}: {'missing' if v is None else 'md5 '+v+', not the study s '+EXPECTED[k]}"
            for k, v in have.items() if v != EXPECTED[k]]


_FP = None


def fingerprint():
    """One short digest of the data files (None when a file is missing); 'study' marks the study's exact files."""
    global _FP
    if _FP is None:
        have = files()
        if any(v is None for v in have.values()):
            return None
        d = hashlib.md5(json.dumps(have, sort_keys=True).encode()).hexdigest()[:12]
        _FP = dict(digest=d, study=have == EXPECTED)
    return _FP
