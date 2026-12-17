"""The generator's profiles (DESIGN.md sections 3, 8.1 and 9.2).

    STUDY_REV                 the pinned study revision every profile reads (through gen.source.extract)
    TOPO(tree, root)          the frozen standalone's profile, for check 0: FILES, DRIVERS, FIXES, SWITCHES, SETTINGS and
                              PACKAGE_DOC read from the EXTRACTED pinned standalone/make_topo.py (never the working
                              tree's); src and here inside the extracted tree; dst = root/topo, FOLDS.md = root/FOLDS.md
    KERNEL(tree, root)        this package's profile (section 8): root = dst = kernel/, FOLDS.md inside it, docs on

`tree` is the extracted topology_study/ directory of STUDY_REV (gen.source.extract). Importing this module has no
side effects; a profile only describes a generation, engine.make(profile) runs it.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

from .engine import Profile

STUDY_REV = "8190842"
HERE = Path(__file__).resolve().parents[1]             # standalone_opt/
KERNEL_DIR = HERE/"kernel"

# make_topo.py's FOLDS.md header, as its make() writes it (make_topo.py:584-586 at STUDY_REV)
TOPO_FOLDS_HEADER = (
    "# What make_topo.py folded (generated)\n\nThe adopted method's values folded into the study's text "
    "(make_topo.py step 2), in the definitions topo/ keeps, in the order they were applied. Definitions that only "
    "a dropped branch used are left out of topo/ afterwards.\n\n| module | definition | fold |\n| --- | --- | --- |\n")


def make_topo(tree):
    """The extracted pinned standalone/make_topo.py as a module (its import only defines constants and functions;
    make() runs only under __main__, make_topo.py:592-593). Its own HERE, SRC and DST point into the extracted tree
    and are not used."""
    path = Path(tree)/"standalone"/"make_topo.py"
    spec = importlib.util.spec_from_file_location(f"_make_topo_{STUDY_REV}", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def TOPO(tree, root) -> Profile:
    """The frozen standalone's profile (check 0): regenerates standalone/topo and standalone/FOLDS.md under root."""
    mt, root = make_topo(tree), Path(root)
    return Profile(
        name="TOPO", src=Path(tree)/"ptid", root=root, dst=root/"topo", here=Path(tree)/"standalone",
        package="topo", files=tuple(mt.FILES), drivers=tuple(mt.DRIVERS), package_doc=mt.PACKAGE_DOC,
        fixes={rel: [tuple(x) for x in v] for rel, v in mt.FIXES.items()},
        switches={rel: dict(v) for rel, v in mt.SWITCHES.items()}, settings=dict(mt.SETTINGS),
        folds_path=root/"FOLDS.md", folds_header=TOPO_FOLDS_HEADER, docs=False, seams=())


def KERNEL(tree, root=KERNEL_DIR) -> Profile:
    """This package's profile (section 8). Skeleton: filled in at design step 5."""
    raise NotImplementedError("the KERNEL profile is written at DESIGN.md section 11 step 5")
