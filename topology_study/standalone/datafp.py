"""The input data's fingerprint (2026-12-19 audit): the md5 of every file the cases read, checked against the files the
study used (EXPECTED) by setup_data.py, written to data/MANIFEST.json, recorded in every row and part of run_all's
reuse key, so a row made from other data is never reused or mistaken for the study's."""
import hashlib
import json
import os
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


def data_root():
    """Same selection as topo.cases.edp and topo.runs.main_cases, including relative paths."""
    return Path(os.environ.get("STANDALONE_DATA", DATA)).resolve()


def files(data=None):
    data = data_root() if data is None else Path(data)
    return {k: md5(data/k) if (data/k).is_file() else None for k in EXPECTED}


def check(data=None):
    """The problems with the data in `data` (empty: every file present and the study's)."""
    have = files(data)
    return [f"{k}: {'missing' if v is None else 'md5 '+v+', expected '+EXPECTED[k]}"
            for k, v in have.items() if v != EXPECTED[k]]


def fingerprint(data=None):
    """One short digest of the data files (None when a file is missing); 'study' marks the study's exact files."""
    have = files(data)
    if any(v is None for v in have.values()):
        return None
    d = hashlib.md5(json.dumps(have, sort_keys=True).encode()).hexdigest()[:12]
    return dict(digest=d, study=have == EXPECTED)


_loaded = None


def runtime_fingerprint():
    """Bind a run to its readers. The folded modules select their paths at import."""
    from topo.cases import edp
    from topo.runs import main_cases
    global _loaded
    root = data_root()
    if (edp.OUT.resolve() != (root/"edp_profiles.npz").resolve() or
            main_cases.PV_DIR.resolve() != (root/"pvgis_oviedo_2019").resolve()):
        raise RuntimeError("STANDALONE_DATA changed after import. Set it before starting Python and restart.")
    fp = fingerprint(root)
    if fp is None:
        missing = [k for k in EXPECTED if not (root/k).is_file()]
        raise FileNotFoundError(f"missing data under {root}: {', '.join(missing)}")
    # The readers cache arrays, not paths or file revisions. Never label old arrays with a new digest.
    current = (root, fp["digest"])
    if current != _loaded:
        main_cases.pool_profiles.cache_clear()
        main_cases.pv_profiles.cache_clear()
        _loaded = current
    return fp
