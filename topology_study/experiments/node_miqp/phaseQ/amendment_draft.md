# Phase Q: the registration amendment for test seeds 93-94 (DRAFT, 2026-12-15; revised 2026-12-16 for VAL0)

This is a draft, written before any phase P row and revised after the user's choice of the day-end rule (2026-12-16:
"Use B (margin 0)"; then "Proceed with B (VAL-0) as the final method ... Freeze the verified version, register the
amendment and launch the formal confirmation experiments on seeds 93-94"), so the method is VAL0, not VAS. It is
recorded in EXPERIMENTS.md after the tag is made (with the server preflight at the tag's commit passed) and before any
seed-93 or seed-94 row exists. The text below is what will be recorded, with the tag and its checks filled in. Nothing in it was
chosen from a test row: no seed-93 or seed-94 row exists, and E7's rows (seeds 91-92) were left out of every step
that chose VAL0.

**Registration amendment for test seeds 93-94, fourth freeze (recorded YYYY-MM-DD HH:MM UTC, after the tag and before
any 93-94 row exists).** Test seeds 93-94 confirm the fourth freeze on data never used. The third freeze's amendment (2026-12-13,
XD) is void: no 93-94 row was made under it.

- *Method:* `freeze-20261216` (commit 452c6be; tag object ...). The server preflight passed first (pytest ...;
  the standalone's full check ...; log `~/runs/Q/phaseQ.log`).
  - Algorithm 1 is VAL0's (the same as VAS's): the vote pool and the first tree MIQP; passes of line generation (node MIQP, wide-node price
    gamma 0.5 at nodes wider than K = 9), re-selection and pass swaps, until stable (at most 8). A new tree gets the
    polish alone (no root swap, no prune), then the certificate. No decided step. p_s = 2. The margin m = 4.6 sets the
    certificate and probing's answered questions.
  - The probing day is HG-W without attached questions (the probing day follows `decided_step`), in the
    participants' world of `FLEX_MODEL.md`, as at the second and third freezes; its hourly leader switching keeps m.
    At its end the previous leader is refined by the polish at m alone (no root swap, no prune), and the new tree
    replaces it when its H is lower (margin 0; a tie keeps the leader). The certificates keep m.
- *Data:* as the third freeze's amendment.
  - Each meter's power factor is drawn per hour, uniform on 0.90-0.99.
  - The test pool (651 customers, never used in development): M1, M2s, M2p and M0 on seeds 93 and 94; A1, A2s2,
    A2p and N0 on seed 93, the twins of the seed-93 M cases, as in `main_cases.CONFIRM`; 2 draws each. 24 cases.
  - The 24 cases are four fixed network topologies (52, 68, 74 and 55 meters). Each has 4 M cases (seeds 93 and 94,
    2 load draws each) and 2 A cases (seed 93), whose trees and profiles are their M twins'; only the DERs differ.
    So the confirmation tests new load realisations on these four networks, not new topologies, as E7 did.
  - The server preflight checks again that no row under `~/runs` holds a seed-93 or seed-94 case.
- *Runs,* all from the tag's checkout (`phaseQ/phaseQ.sh`, which starts them when the tag and this amendment are at
  origin; the user's word: "launch the formal confirmation experiments on seeds 93-94"):
  - 8 + 0 and 6 + 0: `main_cases.py run --loads edp --pool test ... --limits mid --budget 12,2000,30000,20000
    --arms SB,XD,VAL0 --days 8` (and `--days 6`), which also give the builders' trees. XD and VAL0 share one search
    per case.
  - 5 + 1: the start rebuilt from exactly 120 passive hours (`day_replay.py starts
    cases:test:M1,M2s,M2p,M0:93,94:2:XD+VAL0 ... --days 6`, and `cases:test:A1,A2s2,A2p,N0:93:2:XD+VAL0`), then the
    probing day from each arm's own start.
  - XD (the third freeze) beside VAL0 at every point: reported, never used to choose. X240 is not run again; its
    confirmation is E7.
  - A job that stops on an error is restarted once with the same command (rows resume by case). A case that fails
    twice is reported as missing, never replaced.
- *Predictions:* 1-5 unchanged (`main_cases.PREDICTIONS`), with VAL0 as "proposed". Prediction 2's rung stays 5 + 1
  against 6 + 0.
- *Reading:*
  - As E7's amendment: MAST accuracy first (`ladder_accuracy.py` on the 5 + 1 rows with `--passive` on the 6 + 0
    rows, case by case, paired one-sided sign tests), then right paths, F1, extra lines and certificates;
    prediction 3 with `diagnostics/wrong_cert_check.py`; the fuse apart (`data_check.py fuse`); the baselines (SB,
    the best builder) beside every x + 0.
  - VAL0 against XD at 8 + 0, 6 + 0, 5 + 0 and 5 + 1, case by case, reported as measured, with the solver check. At
    x + 0 the two trees share one search, so they differ by the end steps alone.
  - The freeze stands whatever these rows show. If VAL0 does worse than XD there, the paper says so.
- *Not the confirmation:* phase P's run 1 (seeds 84-86 and the ablation of VAS on seeds 81-83), the day-end rule
  study on fixed day data (seeds 81-86), phase Q's random probing baseline (seeds 81-86), phase N's ablation,
  the development rows of the paper's tables, and E7's rows, which stay X240's confirmation. No 93-94 outcome is used
  to choose a method or a component.
- *Disclosed:*
  - VAL0 was chosen after the development rows on seeds 81-86: phase N's ablation of XD, phase O (the end steps),
    its follow-up (the leader's prune), phase P's run 1 and the day-end rule study (`DAY_END_RULES_s8186.md`).
  - The steps removed from XD and why: the root swap on a new tree changed no tree (144 of 144); prune on a new tree
    cut small true lines (net -6 meters at 8 + 0); the leader's prune acted once in 96 days and cut a true line; the leader's root swap changed no final tree under
    one day-end rule (96 of 96 in accuracy), and its changes under VAS all fell below m.
  - The day-end margin 0 against m (VAL): +14 meters (12 better / 5 worse) and +11 cabinet lines on 96 day ends,
    no more wrong certificates. Against XD at 5 + 1 it passed every registered criterion but one: its 5 + 1 was
    worse than its own 6 + 0 in 5 cases against XD's 2 (the limit 4; each seed group alone passed). The user chose
    it after that report (2026-12-16).
  - E7's M set tested identification under fixed hourly offers. The same holds here.
