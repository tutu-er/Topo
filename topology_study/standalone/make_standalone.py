"""Make prop/ here from the production package ../ptid/prop:  python make_standalone.py          (--check: only compare)

A copy, file by file and byte by byte, with the exceptions listed below; so there is one Algorithm 1 and one Algorithm 2, and
the production package is the place to change them. Left out: the two adapters to the study's older code (the passive methods
and the real feeders), since that code is not here."""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE, COPY = HERE.parent/"ptid"/"prop", HERE/"prop"
LEFT_OUT = {"baselines/passive.py", "resources/real_feeders.py"}
CHANGES = {                                     # file: [(text in the package, text here)], each found exactly once
    "resources/stored.py": [
        ('ROOT = Path(__file__).resolve().parents[4]\n', 'ROOT = Path(__file__).resolve().parents[2]/"data"\n'),
        ('ROOT/"outputs"/"topology_study"/"edp_profiles.npz"', 'ROOT/"edp_profiles.npz"'),
        ('ROOT/"data_external"/"pvgis_oviedo_2019"', 'ROOT/"pvgis_oviedo_2019"')],
    "resources/cases.py": [
        ('        from .real_feeders import RealFeeder\n        case = RealFeeder(layout, int(seed[1:]), int(draw), hours)\n',
         '        raise ValueError("the real feeders need the repository: python -m ptid.prop there")\n')],
    "__main__.py": [('"""python -m ptid.prop ', '"""python -m prop '), ('prog="python -m ptid.prop"', 'prog="python -m prop"')],
    "__init__.py": [
        ('    python -m ptid.prop A1_0', '    python -m prop A1_0'),
        ('The study\'s older code (ptid/method, ptid/runs) keeps the earlier variants and replays their stored rows. Nothing here imports\n'
         'it but two adapters outside the production path: baselines/passive.py (the passive methods are the older code\'s) and\n'
         'resources/real_feeders.py (the reader of the real feeders\' data set). CODE_GUIDE.md is the map."""',
         'This copy was made by make_standalone.py from the repository\'s ptid/prop, without the passive methods and the real feeders,\n'
         'which need the study\'s older code."""')],
}


def files():
    """{path: text} of the copy as it must be."""
    out = {}
    for p in sorted(SOURCE.rglob("*.py")):
        name = p.relative_to(SOURCE).as_posix()
        if name in LEFT_OUT:
            continue
        text = p.read_text(encoding="utf-8")
        for old, new in CHANGES.get(name, ()):
            if text.count(old) != 1:
                raise SystemExit(f"{name}: {text.count(old)} times in the package, once expected: {old!r}")
            text = text.replace(old, new)
        out[name] = text
    return out


def different():
    """The files of the copy that are not as they must be."""
    want = files()
    have = {p.relative_to(COPY).as_posix(): p.read_text(encoding="utf-8") for p in COPY.rglob("*.py")} if COPY.exists() else {}
    return sorted(k for k in want.keys() | have.keys() if want.get(k) != have.get(k))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true")
    if ap.parse_args().check:
        bad = different()
        print(f"the copy is the package's: {len(files())} files" if not bad else f"not as the package: {bad}")
        return bool(bad)
    want = files()
    for p in list(COPY.rglob("*.py")) if COPY.exists() else ():
        if p.relative_to(COPY).as_posix() not in want:
            p.unlink()
    for name, text in want.items():
        (COPY/name).parent.mkdir(parents=True, exist_ok=True)
        (COPY/name).write_text(text, encoding="utf-8", newline="\n")
    print(f"{len(want)} files written to {COPY}")


if __name__ == "__main__":
    sys.exit(main())
