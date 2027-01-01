"""Put the two data sets the cases need into standalone/data (run once):

    edp_profiles.npz            real customer load profiles: the Non-Synthetic European LV Test System (EDP, Spain;
                                Koirala, Suarez-Ramon, Mohamed, Arboleya, IJEPES 118 (2020) 105712; data DOI
                                10.17632/685vgp64sm.1, CC BY 4.0), homes only, split into a development and a test pool
                                by transformer (topo/cases/edp.py builds it from the dataset)
    pvgis_oviedo_2019/*.csv     PVGIS hourly PV output for east, south and west roofs at Oviedo, 2019 (EU JRC PVGIS;
                                SOURCE.txt), used by the microgrid (M) cases

    python setup_data.py                       # copies them from the repository (outputs/, data_external/)
    python setup_data.py --from DIR            # or from DIR holding edp_profiles.npz and pvgis_oviedo_2019/
"""
import argparse
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--from", dest="src", default=None)
    p.add_argument("--allow-other", action="store_true", help="keep data whose md5 differs from the study's")
    a = p.parse_args()
    data = HERE/"data"
    data.mkdir(exist_ok=True)
    if a.src:
        npz, pv = Path(a.src)/"edp_profiles.npz", Path(a.src)/"pvgis_oviedo_2019"
    else:
        npz, pv = REPO/"outputs"/"topology_study"/"edp_profiles.npz", REPO/"data_external"/"pvgis_oviedo_2019"
    if not npz.exists() or not pv.exists():
        raise SystemExit(f"missing {npz} or {pv}: build edp_profiles.npz with topo/cases/edp.py from the EDP dataset, "
                         "or pass --from DIR")
    import datafp
    shutil.copy2(npz, data/"edp_profiles.npz")
    (data/"pvgis_oviedo_2019").mkdir(exist_ok=True)
    for f in pv.iterdir():
        if f.suffix in (".csv", ".txt"):
            shutil.copy2(f, data/"pvgis_oviedo_2019"/f.name)
    bad = datafp.check(data)            # the copies against the study's files (md5): refuse other data unless asked
    import json
    (data/"MANIFEST.json").write_text(json.dumps(dict(files=datafp.files(data), study=not bad), indent=1),
                                      encoding="utf-8")
    if bad and not a.allow_other:
        raise SystemExit("the data differ from the study's (rows from them are not the study's): " + "; ".join(bad) +
                         "  (--allow-other keeps them; rows then record a different data fingerprint)")
    print("data ready:", sorted(str(x.relative_to(HERE)) for x in data.rglob("*") if x.is_file()),
          "(the study's files)" if not bad else "(NOT the study's files: " + "; ".join(bad) + ")")


if __name__ == "__main__":
    main()
