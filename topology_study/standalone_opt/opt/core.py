"""The kernel boundary (DESIGN.md sections 2, 8.3 and 11 step 4): the ONLY module of opt, checks and tests that
imports `kernel`.

make_kernel.py's trim keeps what the drivers mention: names imported from kernel modules and `alias.attr` on a module
alias bound in the same file (make_topo.py:436-446); a bare module import keeps nothing (make_topo.py:503-505). So
every kernel name that opt, checks or tests use is mentioned here as `module.attr` and reached by the others as
`core.<name>` or `core.<module>.<attr>`; check 2 (e) audits that each such use is mentioned here and resolves.

Mutable kernel state (lists and dicts changed in place, such as probe_cert.CLIMBS or node_probe2.LAST_REFIT) is
aliased here, so `core.CLIMBS` is the kernel's own list. Module globals that the kernel rebinds (search.THREADS, set by
identify.first_tree) are read and set through the module, `core.search.THREADS`.

reset() clears the process-global logs before each job; Capture slices the solver logs around a stage.
"""
from __future__ import annotations

import time

from kernel.method import identify, labels, mast, search, sets, solvelog
from kernel.method import model as model_mod
from kernel.runs import households, main_cases, node_probe, node_probe2, node_study, probe_cert, probe_order_exact

# --- Algorithm 1: identify's Settings, first tree and passes ----------------------------------------------------------
Settings = identify.Settings
first_tree = identify.first_tree
passes = identify.passes
pass_log = identify.pass_log
canonical = sets.canonical
grouping = labels.grouping

# --- the model and its line price (the price is an argument: kernel Model(..., price=(kind, eta_hours))) --------------
Model = model_mod.Model
information_ratio = model_mod.information_ratio
line_price = model_mod.line_price

# --- feeders, data, scores (node_study) -------------------------------------------------------------------------------
Feeder = node_study.Feeder
LoadFeeder = node_study.LoadFeeder
Simulator = node_study.Simulator
model_of = node_study.model_of
score = node_study.score
feeder_dict = node_study.feeder_dict
grouping_f1 = node_study.grouping_f1
truth = node_study.truth
root_lines = node_study.root_lines
M = node_study.M
BASE_KW = node_study.BASE_KW

# --- Algorithm 1's refit, its end steps and the certificate (node_probe2) ---------------------------------------------
refit = node_probe2.refit
on_leaves = node_probe2.on_leaves
finish = node_probe2.finish
outcome = node_probe2.outcome
certify = node_probe2.certify
SECONDS = node_probe2.SECONDS
CAPS = node_probe2.CAPS
ARM = node_probe2.ARM
PREV_POLISH = node_probe2.PREV_POLISH
LAST_REFIT = node_probe2.LAST_REFIT
LAST_FINISH = node_probe2.LAST_FINISH
LAST_SEARCH = node_probe2.LAST_SEARCH

# --- the probing day (probe_cert) -------------------------------------------------------------------------------------
probe_day = probe_cert.probe_day
day_end = probe_cert.day_end
cabinet_lines = probe_cert.cabinet_lines
CLIMBS = probe_cert.CLIMBS
DAY_MODEL = probe_cert.DAY_MODEL
CLIMB = probe_cert.CLIMB
DEVICE_CNY = probe_cert.DEVICE_CNY
ORDER_SECONDS = probe_cert.ORDER_SECONDS
ORDER_GAP = probe_cert.ORDER_GAP
LEAD_MARGIN = probe_cert.LEAD_MARGIN
SWITCH_MARGIN = probe_cert.SWITCH_MARGIN

# --- the participants' world (records.world) and the order's settings -------------------------------------------------
PS = node_probe.PS
HOMES = probe_order_exact.HOMES
SHARE = households.SHARE
BATTERY_SHARE = households.BATTERY_SHARE
BAT_KW = households.BAT_KW
BAT_KWH = households.BAT_KWH
BAT_START = households.BAT_START
EXPORT_AUTH = households.EXPORT_AUTH
LOAD_KW = households.LOAD_KW
LOAD_KWH = households.LOAD_KWH
DEFER = households.DEFER
REBOUND = households.REBOUND
SIZES = households.SIZES
flat_rating = households.flat_rating
rating = households.rating
flat_only = households.flat_only
kind_of = households.kind_of

# --- the main cases and their measures ---------------------------------------------------------------------------------
make_main = main_cases.make_main
right_paths = main_cases.right_paths
mast_metrics = main_cases.mast_metrics
mast_of = mast.metrics

# --- process-global solver state ---------------------------------------------------------------------------------------
LOG = solvelog.LOG
STAGE = solvelog.STAGE
MAX = solvelog.MAX
stage = solvelog.stage
SOLVES = search.SOLVES


def kernel_info() -> dict:
    """kernel/KERNEL.json: the study revision, the profile's and every file's sha256, the kept and dropped modules,
    the seams and the Settings fields the kept code reads."""
    import importlib
    import json
    from pathlib import Path
    root = Path(importlib.import_module("kernel").__file__).resolve().parent     # not `module.__file__`: the trim
    return json.loads((root/"KERNEL.json").read_text(encoding="utf-8"))           # would look for a definition


def kernel_modules() -> dict:
    """{file: module} of every kept kernel module, imported (check 2: the kernel imports cleanly). By computed names,
    so the trim does not see them: only the mentions above set its reach."""
    import importlib
    return {rel: importlib.import_module("kernel."+rel[:-3].replace("/", ".").removesuffix(".__init__"))
            for rel in kernel_info()["kept_files"]}


def reset():
    """Per job (section 8.3): clear the process-global logs and the last-call records, and set the node MIQPs' Gurobi
    threads to 1 (search.THREADS is set only by identify.first_tree and is otherwise never reset)."""
    solvelog.LOG.clear()
    solvelog.STAGE[:] = ["other", None]
    search.SOLVES.clear()
    probe_cert.CLIMBS.clear()
    probe_cert.DAY_MODEL.clear()
    node_probe2.LAST_REFIT.clear()
    node_probe2.LAST_FINISH.clear()
    node_probe2.LAST_SEARCH[:] = [None, 0., []]
    search.THREADS = 1


class Capture:
    """`with Capture(name) as cap:` the solver log entries (solvelog.LOG) and node MIQPs (search.SOLVES) made inside
    the block, sliced from the indices at entry; nothing is cleared. log_full: solvelog.LOG reached solvelog.MAX, which
    drops later entries silently (solvelog.py:22, 52-53, 66-67), so the stage's solver claims are inconclusive."""

    def __init__(self, name):
        self.name = name
        self.log, self.solves, self.log_full, self.seconds = [], [], False, 0.

    def __enter__(self):
        self._log0, self._solves0, self._t0 = len(solvelog.LOG), len(search.SOLVES), time.perf_counter()
        return self

    def __exit__(self, *exc):
        self.log = [dict(x) for x in solvelog.LOG[self._log0:]]
        self.solves = list(search.SOLVES[self._solves0:])
        self.log_full = len(solvelog.LOG) >= solvelog.MAX
        self.seconds = time.perf_counter()-self._t0
        return False

    def record(self):
        return dict(name=self.name, log=self.log, solves=[list(s) for s in self.solves], log_full=self.log_full,
                    seconds=self.seconds)
