"""P0's common preflight (EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0", D10: "an explicit
preflight assertion in every script"; the orchestrator's decision 10). A phase script runs it with the same environment
as the step it guards, before the step (settings) and after it (rows), and stops on a non-zero exit. Every failed
check prints "PREFLIGHT FAILED: <why>" and the exit status is 1; otherwise it prints one "PREFLIGHT PASSED" line.

settings (before a step): the environment, the arm registry and the switches.
  - PTID_PENALTY=p2 in the environment and in ptid.method.model; eta (D10: 24 x passive days, from the passive
    history, held fixed through the probing day): PTID_ETA_HOURS unset for x + 0 (--step x0: eta from all the case's
    hours, as WG's x + 0 rows ran), exactly 24 X for every step on a probing day's data (start, day, end = DUAL,
    transfer; 5 + 1: 120, 4 + 1: 96, 3 + 1: 72);
  - seeds at most 92 (never 93, 94 or above; --seeds required for the steps that build cases, x0 and start; --input
    ROWS: the names of the rows a later step reads); the seven reserved EDP hold-out feeders in no registry
    (EDP_HOLDOUT), after the EDP wrapper's runtime registration when the checkout has it (install_edp: edp_wg.py);
  - the arms as registered: WG (select_price "gen", W2's price in the Re-selection, no end step), WS, W0-W2, E2's WGB
    (WG without the wide-node MIQP and end_steps, certified as WG) and W0N (W0 without the Re-selection), the day arm
    VAL0; WGT (2026-12-19: WG with 3600 s per node MIQP and for the first tree's MIQP alone; PROP) and PROP's ablations
    W0T, W0NT, WGBT (W0, W0N, WGB with WGT's two limits); each arm named exists;
  - the probing day's module defaults are the method (START_CLIMB and SWITCH_CLIMB True: the days turn them off by
    switches; m = 4.6 in every role; STAKES, ATTACH, END_CLIMB, STEADY, NEW_LINES; HG-W's weights w_R = 2 p_R, the
    first freeze's weight switches and the devices gone, and the passive rate, its margin, Z_DAY and KAPPA gone (a
    question answered at its target; OF, 2026-12-19); no random baseline, FREEZE_QUESTIONS off);
  - --step day: the overrides are exactly D3 (START_CLIMB=0,SWITCH_CLIMB=0) and the kind's own (fq: FREEZE_QUESTIONS=1,
    uw: STAKES=0); no other step takes overrides;
  - the world after main_cases.probe_settings at the kind's budget: kind "battery" (D20) with battery_world version 2
    (OF, 2026-12-19: the M set's own menus), 12 homes, the caps, psi; with --world-cases also the A1_0 and M1_0 s81
    cases at X + 1 days: Households for A, Microgrids for M, the participants the day's end climb asks, an M hour's
    menu of k/4 of its ranges, within the rating, none below MIN_KW and none without a battery (V4);
  - Gurobi 13.0.0; with --commit, the checkout at that commit and clean (without it the PASSED line says the commit
    was not checked).
rows (after a step): ROWS (--step x0: main_cases run rows; start: day_replay starts rows; day: the probing days, x5)
  - --expect N rows (required), each case once, seeds at most 92, no hold-out feeder and no EDP layout this process
    cannot read (unregistered); the code clean (and at --commit);
  - x0: penalty p2 with eta from all hours (eta_hours None), the case's days X, the arms (--arms, required), each arm's
    certificate as the gate gives it (WGB certified), the first tree's MIQP status recorded, each arm's own search
    in its passes' logs (check_passes: the priced Re-selection of WG / WS / WGB's rule in every pass and none elsewhere,
    the Re-selection in every pass with reselect_every, none without select (W0N), no wide-node MIQP without
    wide_node_miqp (WGB)), and its end steps in its trace (check_end_steps, D5's dependent end steps: none logged
    without end_steps (WGB); WG's family: the root swap skipped and no polish move at margin inf; prune and the decided
    step only where main_cases.one runs them), and its tree laminar (an arm without end steps skips finish's check);
  - start: the start on 24 X hours of a 24 (X + 1)-hour case, penalty p2 with eta_hours 24 X, refit_arm --start-arm and
    its settings in the row (run_switches' refit record and the start's own passes, check_search: the refit record
    cannot tell WG from VAL0), no probing day yet; the world "menus" or "battery" v1 (D20: passive rows stay valid; a
    start's world delivers nothing);
  - day: as start, and the day's arm (VAL0, whose day end logs no pass; start_arm --start-arm), its penalty (p2,
    eta_hours 24 X, the start's eta to 1e-12), the overrides exactly D3 (and the kind's), no added switch, one day of 24
    hours, the world (M days: "battery" v1, every hour's delivery from Microgrids, with the charge logged; A days:
    Households, no charge, in "battery" v1 or "menus", the same homes (D20: the A-set probing days stay valid)); by
    --kind: proposed (no baseline or random record), noord (cap_day 0, no order, nothing committed or settled),
    rand-h / rand-f / exc (the day's baseline rule; orders only in the plan's hours, each hour's CNY within its target;
    EXC one repetition and no fill; RAND-H / RAND-F the registered fill "repair" (A2), recorded in the split and the
    day's targets alike, unless --fill largest says the rows are the labelled spend comparison), fq (no rebuild of
    the questions: asks 0), uw (no question weights), psi (psi in PSI_VALUES); the PASSED line counts the rows of each
    world kind (and names RAND's fill);
  - --end END.json (after DUAL, leader_fixed --dual): every row's record, eta to 1e-12 the row's (D10: estimated from
    the passive history and held fixed), penalty p2, the loop of --loop-arm (default WG) with its registered rule (WG:
    select_price "gen"; --allow-val0-loop: VAL0's loop, leader_fixed without --loop-arm, for ends made before P0),
    made with --whole-tree and --audit (decision 9: every arm's certificate source, an arm's own certificates where it
    did not reuse the day's, the full false-certificate check of a reused tree (D4), and the logging;
    --allow-meter-reuse for ends made before P0), check (a) passed; with --dual-limits ARM (WGT) the records hold
    that arm's search limits (leader_fixed --dual-limits), without it none;
  - --v1-noord-reuse (P1.2M, the one named exception; V1_NOORD_REUSE): P1.2R's NOORD M days and DUAL ends, reused at v2
    after their equivalence was shown: only the listed files (md5 and name; --kind noord --step day --end), whose M days
    must be of "battery" version 1 and power cap version 1 exactly, at P1.2R's code a6f837c (--commit, if given, its
    prefix); every other check stays, and the PASSED line names the exception.
noise (D7: name the cases whose noise estimate is undefined at short data): model.saturated_sigma2 divides by
  (T - k)(n - g) - rank, rank <= min((T - k)(n - g), n (n + 1)) (k = 1 time direction, 3 with the load's profiles; g = 1
  when gamma = 1), so with full-rank columns it is undefined (dof 0) when n (n + 1) >= (T - k)(n - g). Per case name
  (n from the name): the dof at --hours and the first hour it is defined; --build also builds each case's first
  --hours and its Model (node_study.model_of) and reports the error it raises, if any.
Run from topology_study (PYTHONPATH=.):
    python -B experiments/node_miqp/diagnostics/preflight.py settings --step x0|start|day|end|transfer --passive-days X
        [--seeds 81,... (x0, start: required)] [--input ROWS ...] [--arms WG,...]
        [--overrides START_CLIMB=0,SWITCH_CLIMB=0] [--kind KIND] [--budget B] [--start-arm WG] [--world-cases]
        [--commit C] [--layouts F36,...]
    python -B experiments/node_miqp/diagnostics/preflight.py rows ROWS [ROWS ...] --step x0|start|day --passive-days X
        --expect N [--kind KIND [--fill repair|largest]] [--arms ... (x0: required)] [--start-arm WG] [--day-arm VAL0]
        [--end END.json
        [--loop-arm WG | --allow-val0-loop] [--allow-meter-reuse] [--dual-limits WGT]] [--commit C] [--only NAME,...]
        [--v1-noord-reuse]
    python -B experiments/node_miqp/diagnostics/preflight.py noise --hours 72 (--names N,... | --rows ROWS) [--build]
Read only: it writes nothing (settings mode sets this process's probing switches to check them)."""
import argparse
import hashlib
import json
import math
import os
import sys

MAX_SEED = 92                       # development seeds; 93-94 and above are the confirmation's (never built here)
EDP_HOLDOUT = {"feeder35": "37_3", "feeder48": "39_1", "feeder88": "45_8", "feeder108": "49_8", "feeder120": "51_4",
               "feeder126": "52_6", "feeder130": "53_2"}   # D14: the seven unused EDP feeders (their edp_feeder heads,
#                                     e15_feeder_screen.csv), reserved; their outcomes are never accessed
STEPS = ("x0", "start", "day", "end", "transfer")
KINDS = ("proposed", "noord", "rand-h", "rand-f", "exc", "fq", "uw", "psi")
D3 = {"START_CLIMB": 0., "SWITCH_CLIMB": 0.}            # D3: the intraday Climb off on every probing day
KIND_OVERRIDES = {"fq": {"FREEZE_QUESTIONS": 1.},       # decision 2: FQ by its own switch, not SWITCH_MARGIN
                  "uw": {"STAKES": 0.}}
BASELINE_RULE = {"rand-h": "RAND-H", "rand-f": "RAND-F", "exc": "EXC"}
FILLS = ("repair", "largest")                           # RAND's fill (probe_cert.FILLS): "repair" registered (the main
FILL = FILLS[0]                                         # session's A2, before any row); "largest" the labelled spend
#                                                         comparison only (rows --fill largest), never a reported row
BUDGET = (None, None, None, 20000.)                     # homes, CNY per hour, CNY per day, CNY per question (psi m)
PSI_VALUES = (0., 5000., 20000., 80000.)                # D9's psi x 4.6 (reference 20000)
WORLD = "battery"                                       # D20's corrected world
BATTERY_VERSION = 2                                     # OF (2026-12-19): the M set's microgrids form their own menus
OLD_VERSIONS = (1,)                                     # D20's battery world before OF: its passive rows and A days are
#                                                         the same (Households unchanged), its M probing days are not
CAP_VERSION = 3                                         # the cleanup of 2026-12-27: kW per customer (probe_cert.order_cap);
#                                                         rows without run_switches "cap" ran 1, CAP (2026-12-19) 2.
#                                                         OF + CAP: an M probing day of any kind (NOORD's too) must be
#                                                         (battery 2, cap 3); starts and A days may be (1, 1)
OLD_WORLDS = ("menus",)                                 # D20: the A set's homes and every passive row are the same in
#                                                         "menus" and "battery"; M probing days need "battery" v2
V1_NOORD_COMMIT = "a6f837cc0ec5335808efc87e2ed652c96e728444"    # P1.2R's code (phaseP1R.sh), the reused NOORD days'
V1_NOORD_REUSE = {                                      # P1.2M (EXPERIMENTS.md, "P1.2M", notes a3d4389; 2026-12-20): the
    # one named exception to the M days' (battery 2, cap 2): P1.2R's NOORD M days and their DUAL ends (battery 1, cap 1,
    # code a6f837c; ~/runs/P1/closedR, md5_P1R.txt), reused at v2 as "v1, equivalence verified at v2" after NOORD's day
    # was shown the same at a6f837c and 90e65e0 on the 8 seed-81 M cases (deterministic mode: D1 M2p_1 and M1_0, the
    # P1.2M gate the other 6). rows --v1-noord-reuse reads only these files (md5 and name) and accepts their M days'
    # world and cap version 1 and their code a6f837c; every other check stays. md5: name.
    "cec3c1aae12c136a4b5beb870e9a7f87": "x5_WGTnoord_M2p_s8182.jsonl",
    "ba60501f2697babf2bcffcddffe11eb8": "x5_WGTnoord_M2p_s8384.jsonl",
    "5e440c51a28c79cc8bf7aa7a80b7638a": "x5_WGTnoord_M2p_s8586.jsonl",
    "1bbdcb3d57643abd7192864757fde66a": "x5_WGTnoord_M2s_s8182.jsonl",
    "71eee54bbe0850ac698062d4d6099ede": "x5_WGTnoord_M2s_s8384.jsonl",
    "89f16bcca6564196e50a600f95b1509c": "x5_WGTnoord_M2s_s8586.jsonl",
    "b1490bc226c79c75ba5e3aa577217729": "x5_WGTnoord_M0_s8182.jsonl",
    "a94f781bfc985df310c04d0a5c8f8673": "x5_WGTnoord_M0_s8384.jsonl",
    "2a451adf457e0270e2dfdf377f8f865f": "x5_WGTnoord_M0_s8586.jsonl",
    "a0b32ac5e8fd2d4b2e38cb57fab10816": "x5_WGTnoord_M1_s8182.jsonl",
    "9082a1642927015bde797cc454aeefe2": "x5_WGTnoord_M1_s8384.jsonl",
    "f90cff0c5515507bc339864e8b54d776": "x5_WGTnoord_M1_s8586.jsonl",
    "8a1c6db227c9c63e0af6b5df8413dc31": "end_WGTnoord_M2p_s8182.json",
    "9ccdafb7d9d2daebfc8022e51d8a283a": "end_WGTnoord_M2p_s8384.json",
    "f0b51a4e549970f54d0c25d4ced92022": "end_WGTnoord_M2p_s8586.json",
    "383eec4a1276b6fe4ebea67e2621c4a9": "end_WGTnoord_M2s_s8182.json",
    "10e75e78bfdc738ba202332c5524f012": "end_WGTnoord_M2s_s8384.json",
    "0a3588db4c43a813c645c7fab0009e38": "end_WGTnoord_M2s_s8586.json",
    "8e0d049177d9b86279013cc83c0e16b2": "end_WGTnoord_M0_s8182.json",
    "f3621e61c9335a94bac6ddd92ef47105": "end_WGTnoord_M0_s8384.json",
    "d38f1393bc83daec56f4d106d8fe0ab5": "end_WGTnoord_M0_s8586.json",
    "32bf5d44599db0f48897fffbf8214747": "end_WGTnoord_M1_s8182.json",
    "0067a908dfadd038d37181757b42eb60": "end_WGTnoord_M1_s8384.json",
    "ff15b3adbc5a114b864789ad5f6d6fb3": "end_WGTnoord_M1_s8586.json",
}
DIAG = os.path.dirname(os.path.abspath(__file__))
EDP_WRAPPER = "edp_wg"                                  # track C's wrapper (ext_spec 1.5): install() at its import
#                                                         registers F36, F100, F101 at run time
GUROBI = (13, 0, 0)
DAY_ARM = "VAL0"                                        # the probing day's Algorithm 1 (day_replay --arm VAL0)
REFIT_FIELDS = ("labels", "first_votes", "first_seconds", "rounds", "until_stable", "select_loop", "loop_prune",
                "node_seconds", "node_swap", "select", "root_swap", "end_prune", "prev_root_swap", "prev_prune",
                "prev_margin")                          # probe_cert.run_switches' refit record (it holds no price or
#                                                         loop field: WG's and VAL0's records agree; the row's refit_arm
#                                                         and start_arm name the arm)
ETA_TOL = 1e-12


# ------------------------------------------------------------------ settings
def check_env(step, X, env_penalty, penalty, eta_hours):
    """PTID_PENALTY p2 in the environment and the model; eta unset for x + 0, 24 X for a probing day's steps."""
    out = []
    if env_penalty != "p2" or penalty != "p2":
        out.append(f"PTID_PENALTY must be p2 (environment {env_penalty!r}, model.PENALTY {penalty!r})")
    if step not in STEPS:
        out.append(f"unknown step {step!r} (one of {', '.join(STEPS)})")
    elif step == "x0":
        if eta_hours is not None:
            out.append(f"x + 0 takes eta from all the case's hours: PTID_ETA_HOURS must be unset, not {eta_hours}")
    elif eta_hours != 24*X:
        out.append(f"step {step} on {X} passive days needs PTID_ETA_HOURS={24*X} (D10), not {eta_hours}")
    return out


def seed_of(name):
    return int(name.rsplit("_s", 1)[1])


def check_seeds(seeds):
    return [f"seed {s} refused: only development seeds up to {MAX_SEED} (93-94 are the confirmation's)"
            for s in seeds if int(s) > MAX_SEED]


def holdout_heads():
    return set(EDP_HOLDOUT.values())


def install_edp(path=None, name=EDP_WRAPPER):
    """The EDP layouts registered at run time (ext_spec 1.4 (b)) exist only in a process where the wrapper installed
    them: when this checkout has the wrapper, import it and call its install() (ext_spec 1.5 runs it at import; track
    C's wrapper only when called, and installs once per process, so a preflight run through the wrapper, `edp_wg.py run
    preflight.py ...`, keeps the wrapper's own registration), before the registries and the case names are checked, so
    a hold-out feeder registered under a new F name is seen. No wrapper: nothing to install (the static registries
    only). A wrapper that fails to import or install (or refuses: its Refused is a SystemExit) is a failed check."""
    import importlib
    path = path or os.path.join(DIAG, f"{name}.py")
    if not os.path.exists(path):
        return []
    if os.path.dirname(path) not in sys.path:
        sys.path.insert(0, os.path.dirname(path))
    try:
        module = importlib.import_module(name)
        if callable(getattr(module, "install", None)):
            module.install()
    except (Exception, SystemExit) as e:    # noqa: BLE001
        return [f"the EDP wrapper {name}.py did not install (its runtime registration is unknown): {e!r}"]
    return []


def edp_head(name, layouts=None):
    """The edp_feeder head of an EDP case name (main_edp_feeder_<layout>_<draw>_n<n>_s<seed>), else None."""
    if "_feeder_" not in name:
        return None
    layout = name.split("_feeder_", 1)[1].split("_")[0]
    if layouts is None:
        try:
            from ptid.runs.feeder_case import LAYOUTS as layouts
        except Exception:               # noqa: BLE001 (no EDP module: the name's layout is reported unknown)
            layouts = {}
    return layouts.get(layout, f"unknown layout {layout}")


def check_names(names, layouts=None):
    """Case names: development seeds only, no EDP hold-out feeder, and no EDP layout unknown to this process (its
    head cannot be checked: a runtime registration this process did not make, install_edp)."""
    out = []
    heads = holdout_heads()
    for name in names:
        try:
            s = seed_of(name)
        except (ValueError, IndexError):
            out.append(f"{name}: no seed in the name")
            continue
        if s > MAX_SEED:
            out.append(f"{name}: seed {s} refused (only up to {MAX_SEED})")
        head = edp_head(name, layouts)
        if head in heads:
            out.append(f"{name}: an EDP hold-out feeder ({head}) is reserved (D14)")
        elif head is not None and head.startswith("unknown layout"):
            out.append(f"{name}: {head} (not registered in this process: the hold-out check cannot read its feeder)")
    return out


def check_layouts(names, layouts=None):
    """The EDP layouts a step runs (feeder_case.LAYOUTS names): each registered and none a hold-out feeder."""
    if not names:
        return []
    if layouts is None:
        from ptid.runs.feeder_case import LAYOUTS as layouts
    heads = holdout_heads()
    return [f"EDP layout {x}: not registered in feeder_case.LAYOUTS" if x not in layouts else
            f"EDP layout {x}: a hold-out feeder ({layouts[x]}) is reserved (D14)" for x in names
            if x not in layouts or layouts[x] in heads]


def check_edp_registry(layouts=None, feeders=None):
    """No EDP hold-out head in feeder_case.LAYOUTS or edp_feeder.FEEDERS (after any runtime registration)."""
    if layouts is None or feeders is None:
        try:
            from ptid.cases import edp_feeder
            from ptid.runs import feeder_case
        except Exception as e:          # noqa: BLE001
            return [f"cannot import the EDP registries to check the hold-out: {e!r}"]
        layouts, feeders = feeder_case.LAYOUTS, edp_feeder.FEEDERS
    heads = holdout_heads()
    out = [f"feeder_case.LAYOUTS[{k!r}] = {v!r} is an EDP hold-out feeder (D14)" for k, v in layouts.items() if v in heads]
    out += [f"edp_feeder.FEEDERS[{k!r}] is an EDP hold-out feeder (D14)" for k, v in feeders.items()
            if k in heads or (v or {}).get("head") in heads]
    return out


def check_registry(arms=()):
    """The arms as registered (WG, WS, W0-W2, E2's WGB and W0N, the day arm VAL0) and every named arm known."""
    from dataclasses import replace
    from ptid.method import identify
    from ptid.runs import main_cases as mc, node_probe2
    a = mc.arm_settings(mc.limits("mid"))
    out = [f"unknown arm {x!r}" for x in arms if x not in a]
    checks = (
        ("W1 is VLPE; W0 is VLPE with node_gamma 0; W2 is VLPE with node_price_from 3",
         lambda: a["W1"] == a["VLPE"] and replace(a["W0"], node_gamma=.5) == a["VLPE"]
         and replace(a["W2"], node_price_from=0) == a["VLPE"]),
        ("W0 and W2's node price (node_price_from 0 / 3, node_gamma 0 / 0.5)",
         lambda: (a["W0"].node_price_from, a["W2"].node_price_from, a["W0"].node_gamma, a["W2"].node_gamma)
         == (0, 3, 0., .5)),
        ("WG's select_price is 'gen' and WS's 'start'",
         lambda: (a["WG"].select_price, a["WS"].select_price) == ("gen", "start")),
        ("WG and WS are W2 with select_price alone",
         lambda: replace(a["WG"], select_price="") == a["W2"] and replace(a["WS"], select_price="") == a["W2"]),
        ("no arm but WG, WS, WGB, WGT and WGBT prices the Re-selection",
         lambda: all(s.select_price == "" for k, s in a.items() if k not in ("WG", "WS", "WGB", "WGT", "WGBT"))),
        ("PROP's ablations W0T, W0NT, WGBT are W0, W0N, WGB with WGT's two limits alone (2026-12-19)",
         lambda: all(replace(a[k+"T"], node_seconds=a[k].node_seconds, first_seconds=a[k].first_seconds) == a[k]
                     and (a[k+"T"].node_seconds, a[k+"T"].first_seconds) == (a["WGT"].node_seconds,
                                                                             a["WGT"].first_seconds)
                     for k in ("W0", "W0N", "WGB"))),
        ("WGT is WG with 3600 s per node MIQP and for the first tree's MIQP alone (the user, 2026-12-19)",
         lambda: replace(a["WGT"], node_seconds=a["WG"].node_seconds, first_seconds=a["WG"].first_seconds) == a["WG"]
         and (a["WGT"].node_seconds, a["WGT"].first_seconds) == (3600., 3600.)),
        ("select_price changes the search (not identify.END_ONLY)", lambda: "select_price" not in identify.END_ONLY),
        ("W0, W2, WG, WS: K 9, the Re-selection every pass, the polish in the loop and none after it",
         lambda: all(a[k].K == 9 and a[k].reselect_every and a[k].loop_polish and not a[k].end_polish
                     and a[k].select_loop and a[k].select and a[k].node_refinement for k in ("W0", "W2", "WG", "WS"))),
        ("WG has no end step (root swap, end polish, prune, decided step, pair swap)",
         lambda: not any((a["WG"].root_swap, a["WG"].end_polish, a["WG"].end_prune, a["WG"].decided_step,
                          a["WG"].pair_swap)) and node_probe2.end_margin(a["WG"]) == math.inf),
        ("WGB is WG without the wide-node MIQP and end_steps (E2, decision 3)",
         lambda: replace(a["WGB"], wide_node_miqp=True, end_steps=True) == a["WG"]
         and not a["WGB"].wide_node_miqp and not a["WGB"].end_steps),
        ("W0N is W0 without the Re-selection (E2, decision 3)",
         lambda: replace(a["W0N"], select=True) == a["W0"] and not a["W0N"].select),
        ("the certificate: WG, WGB, WGT, W0, W0N, W0T, W0NT, WGBT certified, SB not (main_cases.certified_arm)",
         lambda: all(mc.certified_arm(k, a[k]) for k in ("WG", "WGB", "WGT", "W0", "W0N", "W0T", "W0NT", "WGBT"))
         and not mc.certified_arm("SB", a["SB"])),
        ("the day arm VAL0: no root swap or prune for either tree, the day end's margin 0",
         lambda: not any((a[DAY_ARM].root_swap, a[DAY_ARM].end_prune, a[DAY_ARM].prev_root_swap,
                          a[DAY_ARM].prev_prune, a[DAY_ARM].prev_margin))),
    )
    for what, ok in checks:
        try:
            good = ok()
        except Exception as e:          # noqa: BLE001 (a missing arm or field)
            out.append(f"arm registry: {what}: {e!r}")
            continue
        if not good:
            out.append(f"arm registry: {what} does not hold")
    return out


def check_day_defaults(P=None):
    """The probing day's module defaults are the method (before any switch of this process)."""
    if P is None:
        from ptid.runs import probe_cert as P
    checks = (
        ("START_CLIMB and SWITCH_CLIMB are True (the days turn both off by switches)",
         lambda: P.START_CLIMB is True and P.SWITCH_CLIMB is True),
        ("m = 4.6 in every role (SWITCH_MARGIN, LEAD_MARGIN, M)", lambda: P.SWITCH_MARGIN == P.LEAD_MARGIN == P.M == 4.6),
        ("STAKES, ATTACH, END_CLIMB, STEADY, NEW_LINES on",
         lambda: all(x is True for x in (P.STAKES, P.ATTACH, P.END_CLIMB, P.STEADY, P.NEW_LINES))),
        ("HG-W weights: w_R = 2 p_R = 2 / (1 + e^(g_R / 2)) (g_R = 2: 2 / (1 + e))",
         lambda: abs(P.question_weights({"T": 0., "R": 2.}, "T", {"R": 1.})["R"]-2./(1.+math.e)) < 1e-15),
        ("the first freeze's weight switches and the devices are gone (OF, 2026-12-19)",
         lambda: not any(hasattr(P, x) for x in ("HALF_GAP", "WEIGHTS", "PI", "PHI", "KAPPA_HALF", "DEVICES",
                                                 "A_R", "ROOT", "PASSIVE_HOURS"))),
        ("the passive rate, its margin, Z_DAY and the KAPPA switch are gone: a question is answered at its target "
         "(OF, 2026-12-19)",
         lambda: not any(hasattr(P, x) for x in ("passive_rate", "margin", "Z_DAY", "SAMPLE_HOURS", "KAPPA"))
         and P.target("L1 meter 2") == P.M and P.target("load to root") == P.PLACE_MARGIN),
        ("no random baseline (RANDOM None)", lambda: P.RANDOM is None),
        ("FREEZE_QUESTIONS off", lambda: getattr(P, "FREEZE_QUESTIONS", False) is False),
    )
    out = []
    for what, ok in checks:
        try:
            good = ok()
        except Exception as e:          # noqa: BLE001
            good = False
            what = f"{what} ({e!r})"
        if not good:
            out.append(f"probe_cert defaults: {what} does not hold")
    return out


def parse_overrides(text):
    out = {}
    for x in filter(None, (text or "").split(",")):
        name, _, value = x.partition("=")
        out[name.strip()] = float(value)
    return out


def check_overrides(step, over, kind="proposed", P=None):
    """--step day: exactly D3 and the kind's own overrides, each a probe_cert switch; no other step takes any."""
    if step != "day":
        return [f"overrides {over} given for step {step}: only a probing day takes them"] if over else []
    if P is None:
        from ptid.runs import probe_cert as P
    want = dict(D3, **KIND_OVERRIDES.get(kind, {}))
    out = [] if over == want else [f"the day's overrides must be exactly {want} (D3 and the kind's), not {over}"]
    out += [f"override {name}: no such probe_cert switch" for name in over if not hasattr(P, name)]
    return out


def budget_of(row_budget):
    b = row_budget
    return tuple(None if x is None else float(x) for x in ((b["homes"], b["cap_hour"], b["cap_day"], b["value"]) if isinstance(b, dict) else b))


def check_budget(budget, kind):
    b = budget_of(budget)
    if kind == "noord":
        ok, want = b == (BUDGET[0], BUDGET[1], 0., BUDGET[3]), "cap_day 0"
    elif kind == "psi":
        ok, want = b[:3] == BUDGET[:3] and b[3] in PSI_VALUES, f"psi x m in {PSI_VALUES}"
    else:
        ok, want = b == BUDGET, f"{BUDGET}"
    return [] if ok else [f"budget {b} is not the {kind} kind's ({want})"]


def check_world(budget, arm="WG"):
    """The world and the participants as main_cases.probe_settings sets them in this process."""
    from ptid.runs import households, main_cases as mc, node_probe, node_probe2, probe_cert as P, probe_order_exact
    b = budget_of(budget)
    mc.probe_settings(b, (), arm)
    rs = P.run_switches()
    sw = rs["world"]
    out = []
    if households.WORLD != WORLD or sw.get("kind") != WORLD or households.kind_of({"world": sw}) != WORLD:
        out.append(f"the world is {households.WORLD!r} (run_switches {sw.get('kind')!r}), not {WORLD!r} (D20)")
    if households.BATTERY_VERSION != BATTERY_VERSION or (sw.get("battery_world") or {}).get("version") != BATTERY_VERSION:
        out.append(f"battery_world version {households.BATTERY_VERSION} (recorded "
                   f"{(sw.get('battery_world') or {}).get('version')}), not {BATTERY_VERSION}")
    if P.CAP_VERSION != CAP_VERSION or cap_version(rs) != CAP_VERSION:
        out.append(f"power cap version {P.CAP_VERSION} (recorded {cap_version(rs)}), not {CAP_VERSION}")
    homes = probe_order_exact.NO_LIMIT if b[0] is None else int(b[0])
    if probe_order_exact.HOMES != homes or node_probe2.HOMES != homes:
        out.append(f"homes per order {probe_order_exact.HOMES}, not {homes}")
    if node_probe2.CAPS[node_probe2.ARM] != tuple(float("inf") if x is None else x for x in b[1:3]):
        out.append(f"caps {node_probe2.CAPS[node_probe2.ARM]}, not {(b[1], b[2])}")
    if abs(node_probe.PS.psi-b[3]/node_probe.M) > 1e-12:
        out.append(f"psi {node_probe.PS.psi}, not {b[3]}/{node_probe.M}")
    return out


def check_world_cases(X, seed=81):
    """A1_0 and M1_0 at X + 1 days, the probing day's first hour 24 X: Households (A) and Microgrids (M), the rating
    the day's end climb asks (node_probe.participants), and an M hour's menu (OF): k/4 of the hour's ranges each way,
    within the rating, none below MIN_KW, none without a battery (V4), at the flat prices."""
    from dataclasses import replace
    import numpy as np
    from ptid.runs import households, main_cases as mc, node_probe
    from ptid.runs.node_study import BASE_KW, Simulator
    out = []
    for layout, cls in (("A1", households.Households), ("M1", households.Microgrids)):
        f = replace(mc.make_main(layout, seed, 0, "dev"), hours=24*(X+1))
        w = households.world(f, Simulator(f), 24*X)
        if type(w) is not cls:
            out.append(f"{f.name}: the world gives {type(w).__name__}, not {cls.__name__}")
            continue
        up, down = w.rating()
        if not np.array_equal(up, node_probe.participants(f)[0]):
            out.append(f"{f.name}: the world's rating is not node_probe.participants'")
        if cls is households.Microgrids:
            offers = w.menu(0)
            _, ru, rd = w.last                                  # the hour's ranges (kW)
            p_up, p_down = households.prices()
            K = households.SIZES
            for i, opts in offers.items():
                top, price = {1.: ru[i], -1.: rd[i]}, {1.: p_up, -1.: p_down}
                want = [(s*top[s]*k/K/BASE_KW, abs(s*top[s]*k/K)*price[s]) for s in (-1., 1.) for k in range(1, K+1)
                        if abs(s*top[s]*k/K) >= households.MIN_KW]
                if opts != want:
                    out.append(f"{f.name}: meter {i}'s menu is not k/{households.SIZES} of its ranges at the flat prices")
                if any(a > up[i]+1e-12 or -a > down[i]+1e-12 for a, _ in opts):
                    out.append(f"{f.name}: meter {i} offers above the rating")
            if any(up[i] == 0 and down[i] == 0 for i in offers):
                out.append(f"{f.name}: a meter without a battery offers (V4)")
    return out


def check_solver():
    try:
        import gurobipy
        v = tuple(gurobipy.gurobi.version()[:3])
    except Exception as e:              # noqa: BLE001
        return [f"no Gurobi: {e!r}"]
    return [] if v == GUROBI else [f"Gurobi {v}, not {GUROBI}"]


def check_code(code, commit=None):
    """A row's or this checkout's code record (node_study.code_version): clean, and at `commit` when given."""
    code = code or {}
    out = []
    if code.get("dirty") is not False:
        out.append(f"the code is not a clean checkout (dirty {code.get('dirty')})")
    if commit and not str(code.get("commit") or "").startswith(commit):
        out.append(f"the code is at {code.get('commit')}, not {commit}")
    return out


def check_step_seeds(step, seeds):
    """The seeds a step builds cases for: required (non-empty) for x0 and start, the steps that build cases from
    seeds; each at most 92."""
    out = [] if seeds or step not in ("x0", "start") else \
        [f"step {step} builds cases: give its --seeds (the guard against seeds above {MAX_SEED} runs before the step)"]
    return out+check_seeds(seeds)


def settings(a):
    from ptid.method import model
    from ptid.runs.node_study import code_version
    out = check_env(a.step, a.passive_days, os.environ.get("PTID_PENALTY"), model.PENALTY, model.ETA_HOURS)
    out += install_edp()                                 # before the registries and the names are read
    out += check_step_seeds(a.step, [int(s) for s in filter(None, a.seeds.split(","))])
    if a.input:                                          # the rows a later step reads: their cases' names
        out += [f"input: {m}" for m in check_names([name_of(r) for r in read_rows(a.input)])]
    out += check_layouts([x for x in a.layouts.split(",") if x])
    out += check_edp_registry()
    arms = [x for x in a.arms.split(",") if x]
    out += check_registry(arms+[a.start_arm, DAY_ARM])
    out += check_day_defaults()                          # before probe_settings sets this process's switches
    out += check_overrides(a.step, parse_overrides(a.overrides), a.kind)
    budget = tuple(None if x == "none" else float(x) for x in a.budget.split(",")) if a.budget else \
        ((BUDGET[0], BUDGET[1], 0., BUDGET[3]) if a.kind == "noord" else BUDGET)
    out += check_budget(budget, a.kind)
    out += check_world(budget, a.start_arm)
    if a.world_cases:
        out += check_world_cases(a.passive_days)
    out += check_solver()
    if a.commit:
        out += check_code(code_version(), a.commit)
    eta = model.ETA_HOURS
    return out, (f"settings step={a.step} passive_days={a.passive_days} penalty={model.PENALTY} eta_hours={eta} "
                 f"world={WORLD} v{BATTERY_VERSION} cap v{CAP_VERSION} kind={a.kind} arms={','.join(arms) or '-'} "
                 f"commit={commit_label(a.commit, code_version)}")


def commit_label(commit, code_version):
    """The PASSED line's commit: the one checked (--commit), else this checkout's, marked as not checked."""
    return commit if commit else f"{code_version().get('commit')} (unchecked: no --commit)"


# ------------------------------------------------------------------ rows
def name_of(r):
    return r["feeder"] if isinstance(r["feeder"], str) else r["feeder"]["name"]


def is_m(name):
    """Whether a case's probing day is delivered by microgrids (households.Microgrids in the battery world): a main
    case of layout M...; an EDP feeder case of an M twin (layout F...M, der set: F397M, FIEEEM; not part of P1.4),
    while the own-load layouts and FIEEE (der "") have Households. None for other names."""
    parts = name.split("_")
    if not name.startswith("main_edp_") or len(parts) < 4:
        return None
    from ptid.runs.main_cases import is_microgrid
    return is_microgrid(name)


def check_x0_row(r, X, arms=(), commit=None):
    from ptid.method.sets import laminar
    from ptid.runs import main_cases as mc
    name, out = name_of(r), []
    p, fd = r.get("penalty") or {}, r.get("feeder") or {}
    if p.get("kind") != "p2":
        out.append(f"{name}: penalty {p.get('kind')!r}, not p2")
    if "eta_hours" not in p or p.get("eta_hours") is not None:
        out.append(f"{name}: x + 0 takes eta from all hours (eta_hours None), the row has {p.get('eta_hours', 'none')}")
    if fd.get("hours") != 24*X:
        out.append(f"{name}: {fd.get('hours')} hours, not {24*X} ({X} days)")
    got = sorted(r.get("arms") or {})
    if arms and got != sorted(arms):
        out.append(f"{name}: arms {got}, not {sorted(arms)}")
    settings = mc.arm_settings(mc.limits(r.get("limits") or "mid"))
    for a, x in (r.get("arms") or {}).items():
        if a not in settings:
            out.append(f"{name}: unknown arm {a}")
            continue
        if mc.certified_arm(a, settings[a]) != ("certified" in x):
            out.append(f"{name} {a}: certificate {'missing' if 'certified' not in x else 'not registered'}")
        if settings[a].select_loop and "status" not in ((x.get("trace") or {}).get("first") or {}):
            out.append(f"{name} {a}: the first tree's MIQP status is not recorded")
        if settings[a].select_loop:
            out += [f"{name} {a}: {m}" for m in check_passes([p.get("log") or {} for p in x.get("passes") or []],
                                                            settings[a], a)]
            if not settings[a].wide_node_miqp and (x.get("wide_searches") or {}).get("miqp", 0):
                out.append(f"{name} {a}: {x['wide_searches']['miqp']} node MIQPs at wide nodes in line generation "
                           f"(the arm has none: wide_node_miqp False)")
        out += [f"{name} {a}: {m}" for m in check_end_steps(a, settings[a], x)]
        if not laminar([tuple(C) for C in x.get("tree") or []]):     # an arm without end steps (WGB) skips finish's
            out.append(f"{name} {a}: a crossing tree (lines sharing meters without nesting: no network, never a "
                       f"result)")                                     # laminarity check; every arm's tree, read here
    return out+[f"{name}: {m}" for m in check_code(r.get("code"), commit)]


END_KEYS = ("root_swap", "polish", "after_end")         # main_cases.one's trace of the end steps (root swap, polish)


def check_end_steps(arm, st, x):
    """D5 (each ablation changes only its own components, dependent end steps included): the end steps an x + 0 arm
    ran, read from its row as main_cases.one writes it, against those one() runs for its settings. Revised arms
    (select_loop): end_steps off (WGB), no root swap or polish logged; with the wide-node MIQP (WG, W0, W0N), finish's
    root swap logged, skipped when the arm has none (LAST_FINISH: skipped True), and no polish move when it polishes
    in the loop (end_margin inf); without it (SB), the polish without a root swap (root_swap None). Every arm: prune only
    where one() runs it ((D, D0, L, P, N or the end steps) and PRUNE and end_prune), the decided step's undecided lines
    only where one() runs it (DECIDED and decided_step, revised or without the hidden source)."""
    from ptid.runs import main_cases as mc, node_probe2
    t, out = x.get("trace") or {}, []
    revised = st.select_loop
    ends = revised and st.end_steps
    if revised and not ends:
        logged = [k for k in END_KEYS if k in t]
        if logged:
            out.append(f"end steps logged ({logged}) by an arm without them (end_steps False)")
    elif ends and st.wide_node_miqp:
        rs = t.get("root_swap")
        if not isinstance(rs, dict) or "polish" not in t:
            out.append(f"no end-step record (root_swap {rs!r}, polish {'logged' if 'polish' in t else 'missing'})")
        else:
            if not st.root_swap and rs.get("skipped") is not True:
                out.append(f"a root swap ran ({rs}), which the arm has not (root_swap False)")
            if node_probe2.end_margin(st) == math.inf and t.get("polish"):
                out.append(f"{len(t['polish'])} end polish moves at margin inf (the arm polishes in the loop)")
    elif ends:
        if "polish" not in t or t.get("root_swap", "missing") is not None:
            out.append(f"the basic end (polish, no root swap) not logged (root_swap {t.get('root_swap', 'missing')!r})")
    prunes = (arm in ("D", "D0", "L", "P", "N") or ends) and mc.PRUNE and st.end_prune
    if not prunes and ("prune" in t or x.get("pruned")):
        out.append("prune ran, which one() does not run for the arm")
    if not (mc.DECIDED and st.decided_step) and x.get("undecided"):
        out.append("the decided step ran, which the arm has not (decided_step False)")
    return out


def check_passes(logs, st, arm):
    """The search an arm's row shows it ran (identify.pass_log of every pass; the arm's name and run_switches' refit
    record cannot tell WG from VAL0, W0 or W2): a priced Re-selection of the arm's rule in every pass (WG "gen", WS
    "start", WGB "gen") and none for the other arms; a Re-selection in every pass for arms with reselect_every and
    select (WG, W0), none for arms without select (W0N). logs: the passes' records (empty: none logged)."""
    out = []
    if not logs:
        return ["no pass logged"] if st.select_price else []
    rules = [(x.get("priced") or {}).get("rule") for x in logs]
    if st.select_price and any(r != st.select_price for r in rules):
        out.append(f"a pass without {arm}'s priced Re-selection (select_price {st.select_price!r}): rules {rules}")
    if not st.select_price and any(r is not None for r in rules):
        out.append(f"a priced Re-selection ({rules}) in {arm}, which has none")
    reselect = [x.get("reselect") for x in logs]
    if st.select and st.reselect_every and any(s is None for s in reselect):
        out.append(f"a pass without the Re-selection in {arm} (reselect_every): {reselect}")
    if not st.select and any(s is not None for s in reselect):
        out.append(f"a Re-selection in {arm}, which has none (select False): {reselect}")
    return out


def check_search(name, S, arm, where):
    """A start's or a day end's search (S["end_trace"]["new"]: node_probe2.refit logs its passes when the arm has
    loop_polish) as `arm`'s (check_passes); an arm without loop_polish (VAL0) logs no pass."""
    from ptid.runs import main_cases as mc
    st = mc.arm_settings(mc.limits(mc.PROBE_LIMITS))[arm]
    passes = ((S.get("end_trace") or {}).get("new") or {}).get("passes")
    if not st.loop_polish:
        return [f"{name}: the {where} logged passes, which {arm} does not (no loop_polish)"] if passes else []
    return [f"{name}: the {where}'s search: {m}" for m in check_passes([p.get("log") or {} for p in passes or []],
                                                                         st, arm)]


def refit_of(arm):
    from ptid.runs import main_cases as mc
    st = mc.arm_settings(mc.limits(mc.PROBE_LIMITS))[arm]
    return {k: getattr(st, k) for k in REFIT_FIELDS}


def check_world_kind(kind_w, world, m_day):
    """A row's world (D20, decision 10): an M probing day needs the corrected world, "battery" with battery_world
    version 2 (OF, 2026-12-19); a start (passive: it delivers nothing) and an A day (Households, the same homes in both
    kinds) may also be of the old kind "menus" or of "battery" version 1 (reused). Any other "battery" version and
    "flat" (the first freeze's) are refused."""
    version = (world.get("battery_world") or {}).get("version")
    if kind_w == WORLD:
        if version == BATTERY_VERSION or (version in OLD_VERSIONS and not m_day):
            return []
        return [f"world {WORLD!r} version {version}, not {BATTERY_VERSION}" + (" (an M probing day, OF)" if
                                                                                   version in OLD_VERSIONS else "")]
    if m_day:
        return [f"world {kind_w!r} version {version}, not {WORLD!r} {BATTERY_VERSION} (an M probing day, D20)"]
    if kind_w not in OLD_WORLDS:
        return [f"world {kind_w!r}, not {WORLD!r} {BATTERY_VERSION} or {' or '.join(map(repr, OLD_WORLDS))}"]
    return []


def cap_version(sw):
    """The power cap's revision a rung ran (probe_cert.CAP_VERSION; rows without run_switches "cap" ran 1)."""
    return (sw.get("cap") or {}).get("version", 1)


def check_cap(sw, ordering):
    """A probing day that places orders (`ordering`) needs today's power cap, A and M alike: version 3 (the cleanup of
    2026-12-27, kW per customer) changed both sets' caps. Starts, and NOORD's A days (no order), may be older; NOORD's
    M days keep the rule of CAP (2026-12-19; the reused v1 days have their own named exception)."""
    v = cap_version(sw)
    return [] if not ordering or v == CAP_VERSION else [f"power cap version {v}, not {CAP_VERSION} (a probing day)"]


def check_v1_noord(kind_w, world, sw, kind):
    """P1.2M's named exception (--v1-noord-reuse): a reused NOORD M day of P1.2R is of the world "battery" version 1
    and the power cap version 1 exactly (D20's world before OF and CAP); any other kind, world or cap is refused."""
    v, c = (world.get("battery_world") or {}).get("version"), cap_version(sw)
    if kind != "noord" or kind_w != WORLD or v not in OLD_VERSIONS or c != 1:
        return [f"--v1-noord-reuse reads P1.2R's NOORD M days (kind noord, world {WORLD!r} version 1, power cap version "
                f"1), not kind {kind}, world {kind_w!r} version {v}, power cap version {c}"]
    return []


def check_v1_files(a):
    """P1.2M's named exception: --v1-noord-reuse reads only the files listed in V1_NOORD_REUSE (md5 and name), NOORD
    days (--kind noord --step day) with their DUAL end (--end, listed too), at P1.2R's code (--commit, if given, a
    prefix of V1_NOORD_COMMIT; rows_mode checks the rows' code against V1_NOORD_COMMIT either way)."""
    out = []
    if a.kind != "noord" or a.step != "day" or not a.end:
        out.append("--v1-noord-reuse reads NOORD days with their DUAL end (--kind noord --step day --end END)")
    if a.commit and not V1_NOORD_COMMIT.startswith(a.commit):
        out.append(f"--v1-noord-reuse: the reused days are at P1.2R's code {V1_NOORD_COMMIT[:7]}, not --commit {a.commit}")
    for p in list(a.rows) + ([a.end] if a.end else []):
        base = p.replace(chr(92), "/").rsplit("/", 1)[-1]
        try:
            with open(p, "rb") as fh:
                md5 = hashlib.md5(fh.read()).hexdigest()
        except OSError as e:
            out.append(f"--v1-noord-reuse: {base}: {e}")
            continue
        if V1_NOORD_REUSE.get(md5) != base:
            out.append(f"--v1-noord-reuse: {base} (md5 {md5}) is not one of P1.2R's NOORD M files listed for P1.2M "
                       f"(V1_NOORD_REUSE)")
    return out


def check_probe_row(r, step, X, kind="proposed", start_arm=None, day_arm=DAY_ARM, commit=None, fill=FILL, v1=False):
    """A day_replay row: its start (step start) or its start and probing day (step day); v1 (--v1-noord-reuse, P1.2M):
    an M day is one of P1.2R's NOORD days, battery 1 and cap 1 exactly (check_v1_noord)."""
    from ptid.runs import households, main_cases as mc
    name, out = name_of(r), []
    S = (r.get("splits") or {}).get("1")
    if not S:
        return [f"{name}: no split 1"]
    st0 = S.get("start") or {}
    if S.get("hours") != 24*(X+1) or st0.get("hours") != 24*X:
        out.append(f"{name}: the case's {S.get('hours')} h with a start on {st0.get('hours')} h, not {24*(X+1)} and "
                   f"{24*X}")
    pen = st0.get("penalty") or {}
    if pen.get("kind") != "p2" or pen.get("eta_hours") != 24*X:
        out.append(f"{name}: the start's penalty {pen.get('kind')!r} with eta_hours {pen.get('eta_hours')}, not p2 and "
                   f"{24*X}")
    sw = S.get("switches") or {}
    m_day = step == "day" and is_m(name) is True
    if v1 and m_day:
        out += [f"{name}: {m}" for m in check_v1_noord(households.kind_of(sw), sw.get("world") or {}, sw, kind)]
    else:
        out += [f"{name}: {m}" for m in check_world_kind(households.kind_of(sw), sw.get("world") or {}, m_day)]
        out += [f"{name}: {m}" for m in check_cap(sw, m_day or (step == "day" and kind != "noord"))]
    if r.get("switches"):
        out.append(f"{name}: main_cases switches {r.get('switches')} added (the method runs none)")
    out += [f"{name}: {m}" for m in check_budget(r.get("budget") or (), kind)]
    out += [f"{name}: {m}" for m in check_code(sw.get("code"), commit)]
    arm = (start_arm or r.get("refit_arm")) if step == "start" else day_arm
    if step == "start":
        if start_arm and r.get("refit_arm") != start_arm:
            out.append(f"{name}: the start's arm {r.get('refit_arm')!r}, not {start_arm!r}")
        if S.get("days"):
            out.append(f"{name}: a start row with {len(S['days'])} probing days")
    else:
        if r.get("refit_arm") != day_arm or (start_arm and r.get("start_arm") != start_arm):
            out.append(f"{name}: the day's arm {r.get('refit_arm')!r} from {r.get('start_arm')!r}, not {day_arm!r} from "
                       f"{start_arm!r}")
        p = S.get("penalty") or {}
        if p.get("kind") != "p2" or p.get("eta_hours") != 24*X:
            out.append(f"{name}: the day's penalty {p.get('kind')!r} with eta_hours {p.get('eta_hours')}, not p2 and "
                       f"{24*X}")
        elif pen.get("eta") is None or p.get("eta") is None:
            out.append(f"{name}: eta not recorded (the day's {p.get('eta')}, the start's {pen.get('eta')}; D10)")
        elif not abs(float(p["eta"])-float(pen["eta"])) <= ETA_TOL:
            out.append(f"{name}: the day's eta {p.get('eta')} is not the start's {pen.get('eta')} (D10)")
        o = dict(S.get("overrides") or {})
        added = o.pop("added", [])
        want = dict(D3, **KIND_OVERRIDES.get(kind, {}))
        if {k: float(v) for k, v in o.items()} != want or added:
            out.append(f"{name}: the day's overrides {o} (added {added}), not exactly {want}")
        days = S.get("days") or []
        if len(days) != 1 or [e.get("hour") for e in days[0].get("hourly", [])] != list(range(24)):
            out.append(f"{name}: {len(days)} probing days, not one day of hours 0-23")
        else:
            out += check_day(name, S, days[0], kind, fill)
    if arm:
        try:
            want = refit_of(arm)
        except KeyError:
            out.append(f"{name}: unknown arm {arm!r}")
        else:
            got = {k: (sw.get("refit") or {}).get(k) for k in REFIT_FIELDS}
            if got != want:
                diff = {k: (got[k], want[k]) for k in REFIT_FIELDS if got[k] != want[k]}
                out.append(f"{name}: Algorithm 1's settings in the row are not {arm}'s: {diff}")
    known = mc.arm_settings(mc.limits(mc.PROBE_LIMITS))
    first = start_arm or r.get("refit_arm" if step == "start" else "start_arm")
    if first in known:                          # the start's search as its arm's (WG: priced "gen" in every pass)
        out += check_search(name, st0, first, "start")
    if step == "day" and day_arm in known and len(S.get("days") or []) == 1:
        out += check_search(name, S["days"][0], day_arm, "day end")
    return out


def check_day(name, S, day, kind, fill=FILL):
    """The probing day's world and the kind's own conditions (fill: RAND's fill the rows must hold, the registered
    "repair" unless the rows are the labelled comparison "largest")."""
    out = []
    hourly = day.get("hourly", [])
    soc = ["soc" in (e.get("delivery") or {}) for e in hourly]
    m = is_m(name)
    if m is True and not all(soc):
        out.append(f"{name}: an M day whose hours are not all delivered by Microgrids (no charge logged)")
    if m is False and any(soc):
        out.append(f"{name}: an A day delivered by Microgrids")
    ordered = [e for e in hourly if e.get("order")]
    if kind in ("proposed", "fq", "uw", "psi"):
        if "baseline" in S or "random" in S or any("baseline" in e or "random" in e for e in hourly):
            out.append(f"{name}: a {kind} day with a baseline or random record")
    if kind == "noord":
        if ordered or abs(float(day.get("cost", 0.))) > 0. or abs(float(day.get("settled", 0.))) > 0.:
            out.append(f"{name}: a NOORD day with {len(ordered)} order hours, {day.get('cost')} CNY committed and "
                       f"{day.get('settled')} settled")
    if kind in BASELINE_RULE:
        b = S.get("baseline") or {}
        if b.get("rule") != BASELINE_RULE[kind]:
            out.append(f"{name}: the day's baseline rule {b.get('rule')!r}, not {BASELINE_RULE[kind]!r}")
        if kind == "exc" and b.get("rep") != 1:
            out.append(f"{name}: EXC repetition {b.get('rep')}, not 1")
        if kind == "exc" and "fill" in b:
            out.append(f"{name}: an EXC day with a fill ({b['fill']!r}; EXC has none)")
        if kind != "exc":                       # A2: the registered fill, or the labelled comparison when flagged
            got, logged = b.get("fill"), ((day.get("targets") or {}).get("baseline") or {})
            if got != fill:
                out.append(f"{name}: the day's fill {got!r}, not {fill!r}" + (
                    " (the registered fill is 'repair'; give --fill largest only for the labelled spend comparison)"
                    if fill == FILL else ""))
            if logged and logged.get("fill") != got:
                out.append(f"{name}: the day's targets record the fill {logged.get('fill')!r}, the split {got!r}")
        for e in ordered:
            t = (e.get("baseline") or {}).get("target")
            if t is None:
                out.append(f"{name} hour {e.get('hour')}: an order outside the plan's hours")
            elif float(e.get("cost", 0.)) > float(t)+.05+1e-9:     # the hourly cost is logged to 0.1 CNY
                out.append(f"{name} hour {e.get('hour')}: {e.get('cost')} CNY above the hour's target {t}")
    if kind == "fq" and (day.get("targets") or {}).get("asks", 0):
        out.append(f"{name}: an FQ day rebuilt its questions ({day['targets']['asks']} times)")
    if kind == "uw" and any("weight" in e for e in hourly):
        out.append(f"{name}: a UW day weighed its questions")
    return out


def check_rows(rows, step, X, expect=None, kind="proposed", arms=(), start_arm=None, day_arm=DAY_ARM, commit=None,
               fill=FILL, v1=False):
    names = [name_of(r) for r in rows]
    out = []
    if expect is not None and len(rows) != expect:
        out.append(f"{len(rows)} rows, not {expect}")
    if len(set(names)) != len(names):
        out.append(f"cases repeated: {sorted({n for n in names if names.count(n) > 1})[:5]}")
    out += check_names(names)
    for r in rows:
        fd = r.get("feeder")
        if isinstance(fd, dict) and fd.get("feeder") in holdout_heads():
            out.append(f"{name_of(r)}: an EDP hold-out feeder ({fd['feeder']}) is reserved (D14)")
        if step == "x0":
            out += check_x0_row(r, X, arms, commit)
        elif step in ("start", "day"):
            out += check_probe_row(r, step, X, kind, start_arm, day_arm, commit, fill, v1)
        else:
            out.append(f"rows mode reads steps x0, start and day, not {step}")
            break
    return out


def check_end(end, rows, loop_arm="WG", whole_tree=True, dual_limits=None):
    """DUAL's records (leader_fixed --dual) for the day rows: eta held (D10), the loop (loop_arm, WG by default: the
    record's loop_arm and its registered rule: node_gamma, node_price_from, K, select_price; None: VAL0's loop, the
    record of leader_fixed without --loop-arm, only for ends made before P0), the certificate reuse (decision 9: every
    arm's source; an arm that did not reuse the day's certificates has its own; a reused tree has its full
    false-certificate check, D4) and check (a). dual_limits (WGT, 2026-12-19): the searches' limits the records must
    hold (leader_fixed --dual-limits: that arm's node_seconds and first_seconds); None: records without them."""
    from ptid.runs import main_cases as mc
    a = mc.arm_settings(mc.limits("mid"))
    rule = {k: dict(node_gamma=s.node_gamma, node_price_from=s.node_price_from, K=s.K, select_price=s.select_price)
            for k, s in a.items()}
    want = loop_arm or DAY_ARM                  # leader_fixed's loop without --loop-arm: VAL0's (VLP's) rule
    out = [] if want in rule else [f"unknown loop arm {loop_arm!r}"]
    if dual_limits and dual_limits not in a:
        out.append(f"unknown --dual-limits arm {dual_limits!r}")
    want_lim = dict(arm=dual_limits, node_seconds=a[dual_limits].node_seconds,
                    first_seconds=a[dual_limits].first_seconds) if dual_limits in a else None
    for r in rows:
        name = name_of(r)
        rec = end.get(name)
        if rec is None:
            out.append(f"{name}: no DUAL record")
            continue
        p, eta = rec.get("penalty") or {}, ((r["splits"]["1"].get("penalty")) or {}).get("eta")
        if p.get("kind") != "p2":
            out.append(f"{name}: DUAL's penalty {p.get('kind')!r}, not p2")
        if eta is None or p.get("eta") is None or abs(float(p["eta"])-float(eta)) > ETA_TOL:
            out.append(f"{name}: DUAL's eta {p.get('eta')} is not the day's {eta} (D10: held from the passive history)")
        if rec.get("loop_arm") != loop_arm:
            got_l = repr(rec["loop_arm"]) if rec.get("loop_arm") else "None (VAL0's loop: no --loop-arm)"
            want_l = repr(loop_arm) if loop_arm else "None (VAL0's loop, --allow-val0-loop)"
            out.append(f"{name}: DUAL's loop {got_l}, not {want_l}")
        if loop_arm == "WG" and (rec.get("loop_rule") or {}).get("select_price") != "gen":
            out.append(f"{name}: DUAL's loop rule {rec.get('loop_rule')} is not WG's (select_price 'gen')")
        if want in rule:
            got = {k: (rec.get("loop_rule") or {}).get(k, "") if k == "select_price" else
                   (rec.get("loop_rule") or {}).get(k) for k in rule[want]}
            if got != rule[want]:
                out.append(f"{name}: DUAL's loop rule {got} is not {want}'s {rule[want]}")
        if (dual_limits is None or want_lim is not None) and rec.get("dual_limits") != want_lim:
            out.append(f"{name}: DUAL's search limits {rec.get('dual_limits')} (leader_fixed --dual-limits), not "
                       f"{want_lim or 'none: the loop arm limits (no --dual-limits)'}")
        if whole_tree:
            src = rec.get("cert_source") or {}
            if not (rec.get("p0") or {}).get("audit") or not {"solve_log", "node_h", "audit"} <= set(rec):
                out.append(f"{name}: DUAL ran without --audit (decision 9's logging: the solves with their gaps in H, "
                           f"WG's price of the lines entering through T_L^0)")
            if not (rec.get("p0") or {}).get("whole_tree"):
                out.append(f"{name}: DUAL ran without --whole-tree (decision 9: certificates reused on meters alone)")
            elif set(src) != set(rec.get("why") or {}) or \
                    any(not x.get("logged") and a not in (rec.get("outcomes") or {}) for a, x in src.items()):
                out.append(f"{name}: DUAL's certificates: an arm without its source or its own certificate "
                           f"(cert_source {sorted(src)}, arms {sorted(rec.get('why') or {})}, outcomes "
                           f"{sorted(rec.get('outcomes') or {})})")
            else:
                unchecked = sorted(a for a, x in src.items() if x.get("logged") and "full_wrong" not in
                                   (x.get("full") or {}))
                if unchecked:
                    out.append(f"{name}: DUAL reused the day's certificates for {unchecked} without the reused tree's "
                               f"full false-certificate check (D4: the day's record holds only the restricted count)")
        if not rec.get("ok_a"):
            out.append(f"{name}: DUAL's check (a) failed (err_new {rec.get('err_new')})")
    extra = sorted(set(end)-{name_of(r) for r in rows})
    if extra:
        out.append(f"DUAL records for cases not in the rows: {extra[:5]}")
    return out


def read_rows(paths):
    return [json.loads(x) for p in paths for x in open(p, encoding="utf-8") if x.strip()]


def world_counts(rows):
    """The probing rows' world kinds, counted (reported in the PASSED line: which rows are of the old kind)."""
    from collections import Counter
    from ptid.runs import households
    kinds = Counter(households.kind_of(((r.get("splits") or {}).get("1") or {}).get("switches")) for r in rows)
    return ",".join(f"{k}:{v}" for k, v in sorted(kinds.items()))


def version_counts(rows):
    """The probing rows' (battery world, power cap) versions, counted, for the PASSED line: "b2/c2" is OF + CAP's,
    "b1/c1" D20's before both, "b-" a row outside the battery world (households.battery_world, run_switches "world";
    cap_version)."""
    from collections import Counter

    def pair(r):
        sw = ((r.get("splits") or {}).get("1") or {}).get("switches") or {}
        b = ((sw.get("world") or {}).get("battery_world") or {}).get("version")
        return f"b{'-' if b is None else b}/c{cap_version(sw)}"
    return ",".join(f"{k}:{v}" for k, v in sorted(Counter(pair(r) for r in rows).items()))


def rows_mode(a):
    out = install_edp()                         # before the names are read (runtime-registered EDP layouts)
    rows = read_rows(a.rows)
    only = lambda name: not a.only or any(s in name for s in a.only.split(","))
    if a.only:                                  # smoke tests: the cases whose names hold one of these substrings
        rows = [r for r in rows if only(name_of(r))]
    arms = [x for x in a.arms.split(",") if x]
    if a.step == "x0" and not arms:
        out.append("x + 0 rows: give --arms (the arms each row must hold)")
    if a.fill != FILL and a.kind not in ("rand-h", "rand-f"):
        out.append(f"--fill {a.fill} reads RAND-H / RAND-F rows (--kind rand-h or rand-f), not kind {a.kind}")
    v1 = a.v1_noord_reuse                       # P1.2M's named exception: the listed files only, at P1.2R's code
    if v1:
        out += check_v1_files(a)
    out += check_rows(rows, a.step, a.passive_days, a.expect, a.kind, arms, a.start_arm, a.day_arm,
                      (a.commit or V1_NOORD_COMMIT) if v1 else a.commit, a.fill, v1)
    if a.end:
        if a.step != "day":
            out.append("--end reads the probing days' rows (--step day)")
        else:
            end = {k: v for k, v in json.load(open(a.end, encoding="utf-8")).items() if only(k)}   # (--only: its cases)
            out += check_end(end, rows, None if a.allow_val0_loop else a.loop_arm, not a.allow_meter_reuse,
                             a.dual_limits)
    elif a.allow_val0_loop:
        out.append("--allow-val0-loop reads a DUAL end (--end)")
    if a.dual_limits and not a.end:
        out.append("--dual-limits reads a DUAL end (--end)")
    worlds = f" worlds={world_counts(rows)} versions={version_counts(rows)}" if a.step in ("start", "day") else ""
    return out, (f"rows {' '.join(p.replace(chr(92), '/').rsplit('/', 1)[-1] for p in a.rows)} step={a.step} "
                 f"passive_days={a.passive_days} n={len(rows)} kind={a.kind}{worlds}"
                 + (f" fill={a.fill}{'' if a.fill == FILL else ' (the labelled spend comparison)'}"
                    if a.kind in ("rand-h", "rand-f") else "")
                 + (f" end={a.end.replace(chr(92), '/').rsplit('/', 1)[-1]} loop="
                    f"{'VAL0' if a.allow_val0_loop else a.loop_arm}" if a.end else "")
                 + (f" dual_limits={a.dual_limits}" if a.dual_limits else "")
                 + (f" v1_noord_reuse=P1.2M ({len(a.rows) + bool(a.end)} listed files, code {V1_NOORD_COMMIT[:7]})"
                    if v1 else ""))


# ------------------------------------------------------------------ noise (D7)
def noise_dof(n, hours, load=False, gamma_one=False):
    """The saturated noise fit's degrees of freedom when its columns have full rank (model.saturated_sigma2):
    (T - k)(n - g) - min((T - k)(n - g), n (n + 1)), k = 1 (3 with the load's two profiles), g = 1 when gamma = 1.
    0: the estimate is undefined (division by zero)."""
    k = 3 if load else 1
    rows = (hours-k)*(n-int(gamma_one))
    return rows-min(rows, n*(n+1))


def first_defined(n, load=False, gamma_one=False):
    """The fewest hours T with a defined noise estimate."""
    T = 1
    while noise_dof(n, T, load, gamma_one) <= 0:
        T += 1
    return T


def n_of(name):
    return int(name.split("_n")[1].split("_")[0])


def noise_mode(a):
    names = [x for x in a.names.split(",") if x]+[name_of(r) for r in read_rows(a.rows)]
    if not names:
        return ["noise: give --names or --rows"], "noise"
    out = install_edp()+check_names(names)
    if out:
        return out, "noise"
    print(f"| case | n | dof at {a.hours} h (no load) | with the load | first hour defined (no load / load) |"
          + (" built |" if a.build else ""))
    print("| --- | ---: | ---: | ---: | --- |" + (" --- |" if a.build else ""))
    bad = []
    for name in sorted(dict.fromkeys(names)):
        n = n_of(name)
        d0, d1 = noise_dof(n, a.hours), noise_dof(n, a.hours, load=True)
        note = ""
        if a.build:
            from dataclasses import replace
            from ptid.runs import main_cases as mc
            from ptid.runs.node_study import Simulator, model_of
            pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
            f = replace(mc.make_main(layout, int(seed[1:]), int(draw), pool), hours=a.hours)
            try:
                m, load = model_of(Simulator(f).history())
                note = f" defined (sigma2 {m.sigma2:.3g}, load {load}) |"
            except Exception as e:      # noqa: BLE001 (the undefined estimate: named, not dropped)
                note = f" {type(e).__name__}: {e} |"
        if d0 <= 0:
            bad.append(name)
        print(f"| {name} | {n} | {d0} | {d1} | {first_defined(n)} / {first_defined(n, True)} |{note}")
    print(f"undefined at {a.hours} h without the load: {len(bad)} of {len(names)} cases"
          + (f" ({', '.join(bad)})" if bad else ""))
    return [], f"noise hours={a.hours} cases={len(names)} undefined={len(bad)}"


# ------------------------------------------------------------------ CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="mode", required=True)
    s = sub.add_parser("settings")
    r = sub.add_parser("rows")
    r.add_argument("rows", nargs="+")
    for p in (s, r):
        p.add_argument("--step", required=True, choices=STEPS)
        p.add_argument("--passive-days", type=int, required=True)
        p.add_argument("--kind", default="proposed", choices=KINDS)
        p.add_argument("--arms", default="")
        p.add_argument("--start-arm", default="WG")
        p.add_argument("--commit", default="")
    s.add_argument("--seeds", default="", help="the seeds the step builds (required for x0 and start)")
    s.add_argument("--input", nargs="*", default=[], help="rows the step reads (their names: seeds, hold-out feeders)")
    s.add_argument("--layouts", default="", help="EDP layouts the step runs (F36,...): none may be a hold-out feeder")
    s.add_argument("--overrides", default="")
    s.add_argument("--budget", default="", help="homes,cap_hour,cap_day,value, each a number or none (default: the kind's)")
    s.add_argument("--world-cases", action="store_true", help="also build A1_0 and M1_0 s81 and check their worlds")
    r.add_argument("--expect", type=int, required=True, help="the number of rows the step must have written")
    r.add_argument("--day-arm", default=DAY_ARM)
    r.add_argument("--fill", default=FILL, choices=FILLS,
                   help="RAND-H / RAND-F rows: the registered fill 'repair' (default); 'largest' only for the labelled "
                        "spend comparison")
    r.add_argument("--end", default="")
    r.add_argument("--loop-arm", default="WG", help="DUAL's loop arm (leader_fixed --loop-arm; default WG)")
    r.add_argument("--allow-val0-loop", action="store_true",
                   help="an end made before P0 with VAL0's loop (leader_fixed without --loop-arm); overrides --loop-arm")
    r.add_argument("--allow-meter-reuse", action="store_true",
                   help="an end made before P0 (no --whole-tree or --audit: older rows)")
    r.add_argument("--dual-limits", default=None,
                   help="WGT (2026-12-19): the end's searches ran with this arm's node and first-tree limits "
                        "(leader_fixed --dual-limits); default: none recorded")
    r.add_argument("--only", default="", help="the cases to read (comma-separated substrings of the names; smoke tests)")
    r.add_argument("--v1-noord-reuse", action="store_true",
                   help="P1.2M: P1.2R's NOORD M days and ends (V1_NOORD_REUSE, by md5), battery 1 and cap 1 at a6f837c")
    n = sub.add_parser("noise")
    n.add_argument("--hours", type=int, required=True)
    n.add_argument("--names", default="")
    n.add_argument("--rows", nargs="*", default=[])
    n.add_argument("--build", action="store_true")
    a = ap.parse_args(argv)
    try:
        out, what = {"settings": settings, "rows": rows_mode, "noise": noise_mode}[a.mode](a)
    except Exception as e:              # noqa: BLE001 (a check that cannot run is a failed check)
        out, what = [f"{type(e).__name__}: {e}"], a.mode
    if out:
        for m in out[:40]:
            print(f"PREFLIGHT FAILED: {m}", flush=True)
        if len(out) > 40:
            print(f"PREFLIGHT FAILED: ... and {len(out)-40} more", flush=True)
        return 1
    print(f"PREFLIGHT PASSED {what}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
