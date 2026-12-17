"""The study side of the checks (DESIGN.md section 9.1), run in a subprocess on the pinned study tree that gen.source
extracts (PYTHONPATH = that tree's topology_study/), never on the working tree's ptid/. The calling process imports
nothing from ptid; the subprocess imports nothing from kernel or opt.

    study(tree, what, *args, kind="orig", eta_hours=None)
                              runs QUERIES[what](*args) in a subprocess on `tree` and returns its JSON answer
    child_env(tree, kind, eta_hours)
                              the subprocess's environment: os.environ with every PTID_* removed, then PTID_PENALTY,
                              PTID_ETA_HOURS and PTID_P_S=2 set explicitly, PYTHONPATH = tree and one thread (the only
                              environment access in checks/: check 2 (c)'s allow-list)

One subprocess per call, so per (kind, eta_hours): the study's model.py reads the price once at import (model.py:35-41
at 8190842). Every answer carries where the subprocess imported ptid from and the price its model.py read.

Queries (run in the subprocess):
    arms(names)               {arm: asdict(main_cases.arm_settings(limits("mid"))[arm])} (check 1: the SETTINGS fold;
                              check 3 compares the options' Settings with them)
    forms(specs)              [asdict(replace(arm, **changes)) for each [arm, changes]] (check 3: the study's Settings
                              of each option form, e.g. W2 with reselect_every False for OPT with reselect "conditional")
The later checks (4-7, DESIGN.md steps 7-10) add their queries here.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

PRICE_KINDS = ("orig", "bic", "p2")


def child_env(tree, kind="orig", eta_hours=None) -> dict:
    """The study subprocess's environment (9.1): every PTID_* of this process dropped, then the price set explicitly
    (PTID_ETA_HOURS "0" means None: all the Model's hours), p_s = 2, PYTHONPATH = the extracted tree, one thread."""
    import os
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith("PTID_")}
    env.update(PTID_PENALTY=kind, PTID_ETA_HOURS=str(eta_hours or 0), PTID_P_S="2", PYTHONPATH=str(Path(tree)),
               PYTHONIOENCODING="utf-8", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    return env


def study(tree, what, *args, kind="orig", eta_hours=None):
    """QUERIES[what](*args) in a subprocess on the extracted tree; its answer. Raises AssertionError when the
    subprocess fails, imports ptid from anywhere but `tree`, or read another price than (kind, eta_hours)."""
    if kind not in PRICE_KINDS:
        raise ValueError(f"price kind must be orig, bic or p2, not {kind!r}")
    tree = Path(tree).resolve()
    r = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--study", json.dumps([what, *args])],
                       cwd=str(tree), env=child_env(tree, kind, eta_hours), capture_output=True, text=True,
                       encoding="utf-8")
    if r.returncode:
        raise AssertionError("the study's subprocess failed: "+(r.stderr.strip().splitlines() or ["?"])[-1])
    out = json.loads(r.stdout.strip().splitlines()[-1])
    where = Path(out["ptid"]).resolve()
    if where != tree/"ptid":
        raise AssertionError(f"the study's subprocess imported ptid from {where}, not from the extracted {tree}")
    if out["price"] != [kind, eta_hours]:
        raise AssertionError(f"the study's subprocess read the price {out['price']}, not {[kind, eta_hours]}")
    return out["answer"]


# ======================================================================================================================
# the study side (in the subprocess only)
# ======================================================================================================================

def arms(names):
    from dataclasses import asdict
    from ptid.runs import main_cases as mc
    all_arms = mc.arm_settings(mc.limits("mid"))
    return {a: asdict(all_arms[a]) for a in names}


def forms(specs):
    from dataclasses import asdict, replace
    from ptid.runs import main_cases as mc
    all_arms = mc.arm_settings(mc.limits("mid"))
    return [asdict(replace(all_arms[a], **changes)) for a, changes in specs]


QUERIES = {"arms": arms, "forms": forms}


def _child(argv):
    what, *args = json.loads(argv[argv.index("--study")+1])
    from ptid.method import model
    answer = json.loads(json.dumps(QUERIES[what](*args), default=str))
    print(json.dumps(dict(answer=answer, ptid=str(Path(model.__file__).resolve().parents[1]),     # ptid/method/model.py
                          price=[model.PENALTY, model.ETA_HOURS])))
    return 0


if __name__ == "__main__":
    sys.exit(_child(sys.argv))
