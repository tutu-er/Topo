"""The equivalence checks of DESIGN.md section 9.2.

    python checks/check_opt.py --quick       # checks 0-2 (3 and 4 are added at design steps 6 and 7)
    python checks/check_opt.py 0 2           # the named checks only

Exit code 0 when every check passes, 1 on any failure, 2 when a check is skipped or inconclusive (as the frozen
standalone/check_equivalence.py). Each check writes results/checks/<n>.json.

0. Engine faithful: the TOPO profile (the extracted pinned make_topo.py's constants) regenerates standalone/topo/ and
   standalone/FOLDS.md into a temp root; their file set and bytes equal the pinned blobs (LF-normalised).
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]               # standalone_opt/
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from gen import engine, profiles, source                 # noqa: E402

STUDY_REV = profiles.STUDY_REV
STANDALONE = "topology_study/standalone"


def lf(b: bytes) -> bytes:
    return b.replace(b"\r\n", b"\n")


def compare_trees(made: dict, want: dict, what: str) -> list:
    """Differences between two {name: bytes} maps, LF-normalised."""
    bad = [f"{what}: {name} only in the pinned blobs" for name in sorted(set(want)-set(made))]
    bad += [f"{what}: {name} only in the generated tree" for name in sorted(set(made)-set(want))]
    bad += [f"{what}: {name} differs" for name in sorted(set(made) & set(want)) if lf(made[name]) != lf(want[name])]
    return bad


def files_under(root: Path) -> dict:
    return {x.relative_to(root).as_posix(): x.read_bytes() for x in sorted(root.rglob("*")) if x.is_file()}


def check0():
    """Engine faithful (section 9.2 check 0)."""
    with source.source(STUDY_REV) as tree, tempfile.TemporaryDirectory(prefix="opt_check0_") as tmp:
        root = Path(tmp)
        p = profiles.TOPO(tree, root)
        engine.make(p)
        top = sorted(x.name for x in root.iterdir())
        bad = [] if top == ["FOLDS.md", "topo"] else [f"the TOPO profile wrote {top} under its root"]
        made = files_under(root/"topo")
        want = source.blobs(STUDY_REV, f"{STANDALONE}/topo")
        bad += compare_trees(made, want, "topo")
        bad += compare_trees({"FOLDS.md": (root/"FOLDS.md").read_bytes()},
                             {"FOLDS.md": source.blob(STUDY_REV, f"{STANDALONE}/FOLDS.md")}, "FOLDS")
    if bad:
        raise AssertionError("; ".join(bad[:8]))
    return (f"standalone/topo ({len(made)} files) and FOLDS.md regenerated from {STUDY_REV} with TOPO equal the "
            f"pinned blobs byte for byte (LF-normalised)")


CHECKS = {0: check0}
QUICK = (0,)


def run(numbers):
    out_dir = HERE/"results"/"checks"
    out_dir.mkdir(parents=True, exist_ok=True)
    codes = []
    for n in numbers:
        t0 = time.perf_counter()
        try:
            msg = CHECKS[n]()
            status = "skip" if msg.startswith("skipped") else "pass"
        except AssertionError as e:
            msg, status = str(e), "fail"
        except Exception:                                # an error is a failure, with its traceback
            msg, status = traceback.format_exc().strip().splitlines()[-1], "fail"
            traceback.print_exc()
        secs = time.perf_counter()-t0
        (out_dir/f"{n}.json").write_bytes(json.dumps(dict(check=n, status=status, message=msg, seconds=round(secs, 1),
                                                          study_rev=STUDY_REV), indent=1).encode("utf-8")+b"\n")
        print(f"[{status}] check {n} ({secs:.1f} s): {msg}", flush=True)
        codes.append(status)
    passed, skipped, failed = (codes.count(x) for x in ("pass", "skip", "fail"))
    print(f"{passed} passed, {skipped} skipped, {failed} failed")
    return 1 if failed else 2 if skipped else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("numbers", nargs="*", type=int, help="the checks to run (default: --quick)")
    ap.add_argument("--quick", action="store_true", help=f"checks {', '.join(map(str, QUICK))}")
    a = ap.parse_args(argv)
    numbers = a.numbers or list(QUICK)
    unknown = [n for n in numbers if n not in CHECKS]
    if unknown:
        ap.error(f"no check {unknown} (written so far: {sorted(CHECKS)})")
    return run(numbers)


if __name__ == "__main__":
    sys.exit(main())
