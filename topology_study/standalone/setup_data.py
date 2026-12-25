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
import json
import shutil
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--from", dest="src", default=None)
    p.add_argument("--allow-other", action="store_true", help="keep data whose md5 differs from the study's")
    a = p.parse_args()
    data = HERE/"data"
    if a.src:
        npz, pv = Path(a.src)/"edp_profiles.npz", Path(a.src)/"pvgis_oviedo_2019"
    else:
        npz, pv = REPO/"outputs"/"topology_study"/"edp_profiles.npz", REPO/"data_external"/"pvgis_oviedo_2019"
    if not npz.exists() or not pv.exists():
        raise SystemExit(f"missing {npz} or {pv}: build edp_profiles.npz with topo/cases/edp.py from the EDP dataset, "
                         "or pass --from DIR")
    import datafp
    # Validate an independent set. An old destination CSV must not mask an incomplete source.
    with tempfile.TemporaryDirectory(dir=HERE) as temp:
        stage = Path(temp)
        sources = {rel: npz if rel == "edp_profiles.npz" else pv/Path(rel).name for rel in datafp.EXPECTED}
        if (pv/"SOURCE.txt").is_file():
            sources["pvgis_oviedo_2019/SOURCE.txt"] = pv/"SOURCE.txt"
        for rel, src in sources.items():
            if not src.is_file():
                raise SystemExit(f"missing {src}")
            (stage/rel).parent.mkdir(exist_ok=True)
            shutil.copy2(src, stage/rel)
        bad = datafp.check(stage)
        if bad and not a.allow_other:
            raise SystemExit("the data differ from the study's: " + "; ".join(bad) +
                             "  (--allow-other accepts complete alternative data)")
        manifest = dict(files=datafp.files(stage), study=not bad)
        (stage/"MANIFEST.json").write_text(json.dumps(manifest, indent=1), encoding="utf-8")
        for rel in [*sources, "MANIFEST.json"]:
            (data/rel).parent.mkdir(exist_ok=True, parents=True)
            (stage/rel).replace(data/rel)
    if datafp.data_root() != data.resolve():
        print("STANDALONE_DATA selects a different runtime directory:", datafp.data_root())
    print("data ready:", sorted(str(x.relative_to(HERE)) for x in data.rglob("*") if x.is_file()),
          "(the study's files)" if not bad else "(NOT the study's files: " + "; ".join(bad) + ")")


if __name__ == "__main__":
    main()
