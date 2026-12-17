"""Regenerate kernel/ from the pinned study revision (DESIGN.md sections 3, 8 and 11 step 5).

    python make_kernel.py            # writes kernel/ (with FOLDS.md, SEAMS.md and KERNEL.json inside it)
    python make_kernel.py --check    # regenerates into a temp dir and compares with kernel/ byte for byte

The study source is gen.profiles.STUDY_REV extracted from git (gen.source), never the working tree's ptid/. The
profile (gen.profiles.KERNEL): FILES as the frozen standalone's, the FIXES, SEAMS, SWITCHES and SETTINGS of section 8,
the drivers opt/*.py, checks/*.py and tests/*.py (only opt/core.py imports kernel). --check exits 1 on a difference.
"""
from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from gen import engine, profiles, source            # noqa: E402


def files_of(root: Path) -> dict:
    """{path relative to root: bytes} of the generated files (no __pycache__)."""
    root = Path(root)
    return {x.relative_to(root).as_posix(): x.read_bytes() for x in sorted(root.rglob("*"))
            if x.is_file() and "__pycache__" not in x.relative_to(root).parts}


def differences(made: dict, have: dict) -> list:
    """Byte for byte (the generated files are LF; standalone_opt/.gitattributes keeps them LF on every checkout). A
    file that differs only in its line ends is named so."""
    lf = lambda b: b.replace(b"\r\n", b"\n")
    bad = [f"{k}: only in the regenerated kernel" for k in sorted(set(made)-set(have))]
    bad += [f"{k}: only in kernel/" for k in sorted(set(have)-set(made))]
    bad += [f"{k}: differs" + (" only in its line ends (a CRLF checkout? see standalone_opt/.gitattributes)"
                               if lf(made[k]) == lf(have[k]) else "")
            for k in sorted(set(made) & set(have)) if made[k] != have[k]]
    return bad


def generate(root=profiles.KERNEL_DIR):
    """engine.make with the KERNEL profile into root; returns make()'s summary."""
    with source.source(profiles.STUDY_REV) as tree:
        return engine.make(profiles.KERNEL(tree, root))


def check(kernel_dir=profiles.KERNEL_DIR) -> list:
    """The differences between kernel_dir and a fresh generation (empty: byte for byte equal)."""
    with tempfile.TemporaryDirectory(prefix="opt_kernel_") as tmp:
        generate(Path(tmp)/"kernel")
        return differences(files_of(Path(tmp)/"kernel"), files_of(kernel_dir))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true", help="compare a fresh generation with kernel/ (exit 1 if differ)")
    a = ap.parse_args(argv)
    if a.check:
        bad = check()
        print("kernel/ equals a fresh generation byte for byte" if not bad else "\n".join(bad))
        return 1 if bad else 0
    generate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
