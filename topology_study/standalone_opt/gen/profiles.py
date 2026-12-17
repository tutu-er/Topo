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

from .engine import Profile, Seam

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


# ======================================================================================================================
# KERNEL (DESIGN.md sections 7 and 8)
# ======================================================================================================================

# FILES as TOPO's (make_topo.py:31-37 at STUDY_REV; check 1 compares)
FILES = tuple("""cases/__init__.py cases/edp.py cases/paths.py cases/physics.py
method/__init__.py method/anchors.py method/builders.py method/identify.py method/labels.py method/miqp.py
method/mast.py method/model.py method/probe.py method/search.py method/sets.py method/solvelog.py
runs/__init__.py runs/households.py runs/main_cases.py runs/node_confirm.py runs/node_ladder.py runs/node_pipeline.py
runs/node_probe.py
runs/node_probe2.py runs/node_probe_roots.py runs/node_roots.py runs/node_roots_e2e.py runs/node_study.py
runs/probe_cert.py runs/probe_order_exact.py""".split())

# The modules of FILES the trim leaves out, pinned after the first review (2026-12-17; check 1 compares KERNEL.json):
# TOPO's five, plus node_pipeline.py and node_roots_e2e.py, which only the module ST (deleted by a FIX) used
KERNEL_DROPPED = ("cases/paths.py", "method/anchors.py", "runs/node_confirm.py", "runs/node_pipeline.py",
                  "runs/node_probe_roots.py", "runs/node_roots.py", "runs/node_roots_e2e.py")

# The drivers: every file of opt/, checks/ and tests/ (only opt/core.py imports kernel, so it alone sets the reach)
DRIVER_GLOBS = ("opt/*.py", "checks/*.py", "tests/*.py")

KERNEL_DOC = ('"""The study\'s code that standalone_opt runs: topology_study/ptid at 8190842, copied, fixed, seamed, folded and\n'
              'trimmed by ../make_kernel.py (imports renamed ptid -> kernel; FOLDS.md, SEAMS.md, KERNEL.json). Generated: do\n'
              'not edit by hand. ../opt/core.py is the only module that imports it."""\n')

KERNEL_FOLDS_HEADER = (
    "# What make_kernel.py folded (generated)\n\nThe values of the KERNEL profile's SWITCHES and SETTINGS "
    "(gen/profiles.py) folded into the study's text, in the definitions kernel/ keeps, in the order they were applied. "
    "The fold runs on the seamed text (SEAMS.md: rename, FIXES, SEAMS, then the fold), so it also folds seamed text "
    "(refit's `st.<setting>` tests). Definitions that only a dropped branch used are left out of kernel/ afterwards."
    "\n\n| module | definition | fold |\n| --- | --- | --- |\n")

KERNEL_SEAMS_HEADER = (
    "# What make_kernel.py fixed and seamed (generated)\n\nOrder of application in gen/engine.copied(), per module of "
    "the study at 8190842: read the file, LF line ends, rename `ptid.` to `kernel.`, then the FIXES (exact text after "
    "the rename, each found exactly its expected count of times), then the SEAMS (exact text within their scope, each "
    "found exactly its expected count of times; every replacement's offset is recorded for check 1's positional "
    "inverse). **The seams are applied before the fold**: the fold (FOLDS.md) then runs on the seamed text to a fixed "
    "point, and the trim keeps what opt/core.py reaches. Scopes: `module` (the file's text outside its top-level defs "
    "and classes), `func:<name>` (a top-level def), `method:<Class>.<name>`.\n")

# FIXES (section 8.1): data paths to standalone_opt/, the day's budget, and node_probe2's module ST deleted
_W = "standalone_opt/"
KERNEL_FIXES = {
    "cases/paths.py": [(
        'STUDY = Path(__file__).resolve().parents[2]                       # topology_study/\n'
        'OUTPUTS = Path(os.environ.get("PTID_OUTPUTS", STUDY.parent/"outputs"))\n',
        f'STUDY = Path(__file__).resolve().parents[2]                       # {_W}\n'
        'OUTPUTS = STUDY/"results"                                          # run files (not data)\n',
        1, "OUTPUTS: standalone_opt/results; no environment variable")],
    "cases/edp.py": [(
        'OUT = ROOT/"outputs"/"topology_study"/"edp_profiles.npz"\n',
        f'OUT = Path(__file__).resolve().parents[2]/"data"/"edp_profiles.npz"   # {_W}data (setup_data.py)\n',
        1, "the EDP profiles: standalone_opt/data/edp_profiles.npz; no environment variable")],
    "runs/main_cases.py": [(
        'PV_DIR = Path(__file__).resolve().parents[3]/"data_external"/"pvgis_oviedo_2019"\n',
        f'PV_DIR = Path(__file__).resolve().parents[2]/"data"/"pvgis_oviedo_2019"   # {_W}data (setup_data.py)\n',
        1, "the PV profiles: standalone_opt/data/pvgis_oviedo_2019; no environment variable"), (
        '    if name.startswith("feeder_"):              # a real feeder\'s own customers (kernel.runs.feeder_case, E15)\n'
        '        from kernel.runs.feeder_case import feeder_profiles\n'
        '        return feeder_profiles(name)\n', '',
        1, "E15's real EDP feeders (ptid/runs/feeder_case.py, not copied): the main layouts only (as make_topo.py:55-59)")],
    "runs/node_probe2.py": [(
        'from kernel.runs.node_pipeline import SHORT\n', '',
        1, "only the deleted module ST used SHORT"), (
        'from kernel.runs.node_roots_e2e import settings\n', '',
        1, "only the deleted module ST used settings"), (
        'CAPS = {ARM: (150., 2000.)}\n', 'CAPS = {ARM: (2000., 30000.)}\n',
        1, "the day's budget (cap_hour, cap_day) = (2000, 30000) CNY, as day_replay's budget sets it through "
           "main_cases.probe_settings (day_replay.py:190, main_cases.py:1738-1742)"), (
        'ST = settings(SHORT)["D"]\n', '',
        1, "the module's Algorithm 1 settings (SHORT's arm D): refit takes `st` as an argument (seam S4), so no "
           "module ST is left to read"), (
        'PREV_POLISH = 1e-3     # the end of a probing day', 'PREV_POLISH = M        # the end of a probing day',
        1, "the leader's polish margin at a probing day's end: m, as main_cases.probe_settings sets it "
           "(main_cases.py:1756)")],
    "runs/node_probe.py": [(
        'VALUE = 2000.                       # CNY per resolved question',
        'VALUE = 20000.                      # CNY per resolved question',
        1, "the value of a resolved question: 20000 CNY, so PS.psi = 20000 / M at import, as "
           "main_cases.probe_settings builds it (main_cases.py:1742)")],
}

# SWITCHES (section 8.1): make_topo.py:66-80 at STUDY_REV, except probe_cert's ATTACH = False (check 1 compares)
KERNEL_SWITCHES = {
    "runs/probe_cert.py": dict(WEIGHTS="accuracy", PI="decided", KAPPA="usefulness", A_R="one", PHI=True, STAKES=True,
                               STEADY=True, NEW_LINES=True, END_CLIMB=True, ADDITIONS=True, KAPPA_HALF=True,
                               DEVICES=0, AIM_LOG=False, ATTACH=False, HALF_GAP=True, RANDOM=None),
    "runs/node_probe2.py": dict(DECIDED=True, KEEP_BETTER=True, PRUNE_DAYS=True, DEVICES=0, BACKOFF=False,
                                MOVES_FIRST=False, ORDER_RULE="shortlist"),
    "runs/main_cases.py": dict(PRUNE=True, DECIDED=True),
    "method/model.py": dict(P_S=2),
    "runs/households.py": dict(WORLD="menus"),
}
SWITCH_CHANGES = {("runs/probe_cert.py", "ATTACH"): False}      # the declared differences from make_topo's SWITCHES

# SETTINGS (section 8.1): make_topo.py:86-90 minus loop_polish and end_polish (live: the polish option); the 21
# booleans keep VAL0's values, which equal VLPE's (reselect_every is not folded either)
KERNEL_SETTINGS = dict(tighten=True, evidence=False, node_refinement=True, wide_node_miqp=True, node_swap=True,
                       labels=False, until_stable=True, select_loop=True, loop_prune=False, wide_node_greedy=False,
                       node_warm=True, pair_swap=False, select=True, end_steps=True, node_pairs=False,
                       decided_step=False, root_swap=False, end_prune=False, prev_root_swap=False, prev_prune=False,
                       prev_margin=False)
SETTINGS_LIVE = ("loop_polish", "end_polish")                  # make_topo's SETTINGS keys left live here


def _seam(id, file, scope, old, new, count, why):
    return Seam(id=id, file=file, scope=scope, old=old, new=new, count=count, why=why)


_MODEL_INIT = "method:Model.__init__"
_PRICE = ("price = (kind, eta_hours), passed by the driver to every Model of a job (section 7); no environment read")
KERNEL_SEAMS = (
    # S1a: model.py's environment reads, deleted
    _seam("S1a", "method/model.py", "module",
          'PENALTY = os.environ.get("PTID_PENALTY", "orig")   # the P2 study (2026-12-17; experiments/node_miqp/P2/PROTOCOL.md):\n'
          '                              # the base line price beta (H units, per line) of every Model. "orig": p_s ln N / 2 - lam\n'
          '                              # (the method: ln N - 1.96 with p_s = 2); "bic": p_s ln N / 2 (pure BIC, lam = 0); "p2":\n'
          "                              # 1/2 ln[N (1 + (N - 1) eta_s)], eta_s = mu_2 / mu_1 of G_s = sum_i X_i'X_i, X_i = meter\n"
          "                              # i's time-centred (P_i, Q_i) (pu). Read once per process; worker processes inherit the\n"
          '                              # environment\n'
          'ETA_HOURS = int(os.environ.get("PTID_ETA_HOURS", "0")) or None   # "p2": eta_s from the first ETA_HOURS hours only (the\n'
          "                              # passive history of a probing day, held fixed while N grows); None: all the Model's hours\n"
          'if PENALTY not in ("orig", "bic", "p2"):\n'
          '    raise ValueError(f"PTID_PENALTY must be orig, bic or p2, not {PENALTY!r}")\n',
          "", 1, "the price's environment reads and their validation (model.py:35-44) deleted: the price is Model's "
                 "`price` argument (S1b); a pure deletion"),
    # S1b: Model.__init__ takes the price
    _seam("S1b.1", "method/model.py", _MODEL_INIT,
          "    def __init__(self, P, Q, Y, V0sq, u=None, lam=1.96, pq_sigma=.005, *, p_s=None):\n",
          "    def __init__(self, P, Q, Y, V0sq, u=None, lam=1.96, pq_sigma=.005, *, p_s=None, price):\n"
          "        PENALTY, ETA_HOURS = price\n"
          '        if PENALTY not in ("orig", "bic", "p2"):\n'
          '            raise ValueError(f"price kind must be orig, bic or p2, not {PENALTY!r}")\n',
          1, "Model takes the price (kind, eta_hours) as a required keyword; it binds the locals that lines 168-176 "
             "read, unchanged in text; the validation moved from model.py:43-44 (its message without the environment "
             "variable's name)"),
    _seam("S1b.2", "method/model.py", _MODEL_INIT,
          "        self.eta = None\n",
          "        self.eta = None\n"
          "        self.eta_hours = ETA_HOURS\n",
          1, "the eta hours on the Model, for the price records (logging only)"),
    # S2: model_of
    _seam("S2.1", "runs/node_study.py", "func:model_of",
          "def model_of(data, lam=1.96, load=None):\n", "def model_of(data, lam=1.96, load=None, *, price):\n",
          1, _PRICE),
    _seam("S2.2", "runs/node_study.py", "func:model_of",
          "u if load else None, lam), bool(load)", "u if load else None, lam, price=price), bool(load)",
          1, "model_of's Model gets the price"),
    # S3: identify and first_tree
    _seam("S3.1", "method/identify.py", "func:identify",
          "def identify(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), log=None, *, paired_first=None):\n",
          "def identify(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), log=None, *, paired_first=None, price):\n",
          1, _PRICE),
    _seam("S3.2", "method/identify.py", "func:identify",
          "first_tree(P, Q, Y, V0sq, Ppcc, Qpcc, st, say)", "first_tree(P, Q, Y, V0sq, Ppcc, Qpcc, st, say, price=price)",
          1, "identify's first tree gets the price"),
    _seam("S3.3", "method/identify.py", "func:first_tree",
          "def first_tree(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), say=lambda *_: None):\n",
          "def first_tree(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), say=lambda *_: None, *, price):\n",
          1, _PRICE),
    _seam("S3.4", "method/identify.py", "func:first_tree",
          "model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)", "model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s, price=price)",
          1, "first_tree's Model gets the price"),
    # S4: refit takes st and price; every ST token of refit becomes st
    _seam("S4.1", "runs/node_probe2.py", "func:refit",
          "def refit(data, seconds=SECONDS, prev=None, undecided=None, search=None):\n",
          "def refit(data, seconds=SECONDS, prev=None, undecided=None, search=None, *, st, price):\n",
          1, "refit takes Algorithm 1's settings `st` (in place of the module ST, deleted by a FIX) and the price"),
    _seam("S4.2", "runs/node_probe2.py", "func:refit", "ST.", "st.",
          19, "refit's settings are its argument st (14 in code, 5 in the docstring); seamed before the fold, so the "
              "fold folds refit's tests on the SETTINGS keys (end_prune, decided_step, prev_prune, prev_margin)"),
    _seam("S4.3", "runs/node_probe2.py", "func:refit", "ST)", "st)",
          2, "identify(..., ST) and end_margin(ST): without the second, a leftover ST would be written silently "
             "(mentions() records a bare name only when imported or bound) and raise NameError at refit's first call"),
    _seam("S4.4", "runs/node_probe2.py", "func:refit", "(ST:", "(st:",
          1, "the docstring's last ST token: refit has no `ST` left"),
    _seam("S4.5", "runs/node_probe2.py", "func:refit",
          'data["Qpcc"], st)', 'data["Qpcc"], st, price=price)',
          1, "refit's identify gets the price"),
    _seam("S4.6", "runs/node_probe2.py", "func:refit",
          'model_of(data, load=out["gate"]["load"])', 'model_of(data, load=out["gate"]["load"], price=price)',
          1, "refit's model_of gets the price"),
    # S5: probe_day takes the price and the two climbs
    _seam("S5.1", "runs/probe_cert.py", "func:probe_day",
          "def probe_day(f, sim, data, tree, first_hour, seconds=SECONDS, attached=(), world=None):\n",
          "def probe_day(f, sim, data, tree, first_hour, seconds=SECONDS, attached=(), world=None, *, price, start_climb,\n"
          "              switch_climb):\n",
          1, "the probing day takes the price and the climbs (start_climb, switch_climb: the S8 switches, in place of "
             "the module globals START_CLIMB and SWITCH_CLIMB)"),
    _seam("S5.2", "runs/probe_cert.py", "func:probe_day", "model_of(data)", "model_of(data, price=price)",
          1, "the day's start model gets the price"),
    _seam("S5.3", "runs/probe_cert.py", "func:probe_day",
          "model_of(data, load=True)", "model_of(data, load=True, price=price)",
          1, "the day's start model (load kept) gets the price"),
    _seam("S5.4", "runs/probe_cert.py", "func:probe_day",
          "model_of(data, load=load)", "model_of(data, load=load, price=price)",
          2, "every hour's model and the hour-24 model get the price"),
    _seam("S5.5", "runs/probe_cert.py", "func:probe_day",
          "climb_it=START_CLIMB)", "climb_it=start_climb)",
          1, "the start's Climb: the argument start_climb"),
    _seam("S5.6", "runs/probe_cert.py", "func:probe_day",
          "climb_it=SWITCH_CLIMB)", "climb_it=switch_climb)",
          1, "the Climb after a leader switch: the argument switch_climb"),
    _seam("S5m", "runs/probe_cert.py", "module",
          '# Phase S, the intraday Climb ablation (2026-12-17, the user: "D1: retain the initial Climb, but directly rebuild\n'
          "# Questions after each Leader switch. D3: remove both the initial and post-switch Climb. Directly construct Questions\n"
          "# from the current Leader, without additional Polish or iterative climbing\"). True / True is VAL0's day (D0).\n"
          "START_CLIMB = True      # the day's first questions come from the climbed start tree (False: from the start tree)\n"
          "SWITCH_CLIMB = True     # after a leader switch, the questions come from the climbed leader (False: from the leader)\n",
          "", 1, "the module globals START_CLIMB and SWITCH_CLIMB (probe_cert.py:819-823) deleted: probe_day's arguments "
                 "(S5); a pure deletion"),
    # S5b: the day's last Model, kept for its price record (log only)
    _seam("S5b.1", "runs/probe_cert.py", "module",
          "CLIMBS = []     # phase S (log only, 2026-12-17): (passes, the last pass moved) of each climb of the current day\n",
          "CLIMBS = []     # phase S (log only, 2026-12-17): (passes, the last pass moved) of each climb of the current day\n"
          "DAY_MODEL = []      # opt (log only): the day's last Model (after hour 24), for its price record\n",
          1, "a log of the hour-24 Model (outside `targets`)"),
    _seam("S5b.2", "runs/probe_cert.py", "func:probe_day",
          "    model, _ = model_of(data, load=load, price=price)\n"
          "    H = {k: score(model, T) for k, T in trees.items()}\n",
          "    model, _ = model_of(data, load=load, price=price)\n"
          "    DAY_MODEL[:] = [model]\n"
          "    H = {k: score(model, T) for k, T in trees.items()}\n",
          1, "the hour-24 Model stored for its price record (log only; nothing in targets changes)"),
    # S6: day_end takes st and the price
    _seam("S6.1", "runs/probe_cert.py", "func:day_end",
          "def day_end(f, data, lead, seconds=SECONDS, undecided=None):\n",
          "def day_end(f, data, lead, seconds=SECONDS, undecided=None, *, st, price):\n",
          1, "VAL0's day end takes Algorithm 1's settings and the price"),
    _seam("S6.2", "runs/probe_cert.py", "func:day_end", "model_of(data)", "model_of(data, price=price)",
          1, "the End Climb's model gets the price"),
    _seam("S6.3", "runs/probe_cert.py", "func:day_end",
          "model_of(data, load=True)", "model_of(data, load=True, price=price)",
          1, "the End Climb's model (load kept) gets the price"),
    _seam("S6.4", "runs/probe_cert.py", "func:day_end",
          "node_probe2.refit(data, seconds, prev=lead, undecided=undecided)",
          "node_probe2.refit(data, seconds, prev=lead, undecided=undecided, st=st, price=price)",
          1, "the day end's refit gets st and the price"),
)


def drivers(here=HERE):
    """The driver files (relative to here), sorted: every file the DRIVER_GLOBS match."""
    here = Path(here)
    return tuple(sorted({x.relative_to(here).as_posix() for g in DRIVER_GLOBS for x in here.glob(g) if x.is_file()}))


def KERNEL(tree, root=KERNEL_DIR, here=HERE) -> Profile:
    """This package's profile (section 8): from the extracted pinned ptid/ (tree/ptid) into root (= dst; FOLDS.md,
    SEAMS.md and KERNEL.json inside it), the drivers under here."""
    root = Path(root)
    return Profile(
        name="KERNEL", src=Path(tree)/"ptid", root=root, dst=root, here=Path(here), package="kernel", files=FILES,
        drivers=drivers(here), package_doc=KERNEL_DOC, fixes=KERNEL_FIXES, switches=KERNEL_SWITCHES,
        settings=KERNEL_SETTINGS, folds_path=root/"FOLDS.md", folds_header=KERNEL_FOLDS_HEADER, docs=True,
        seams=KERNEL_SEAMS, rev=STUDY_REV, driver_globs=DRIVER_GLOBS, seams_header=KERNEL_SEAMS_HEADER)
