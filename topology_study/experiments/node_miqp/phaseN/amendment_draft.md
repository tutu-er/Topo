# Phase N: the registration amendment for test seeds 93-94 (DRAFT, 2026-12-13)

This is a draft. It is recorded in EXPERIMENTS.md only after the tag (the user's "Yes, tag it") and before any seed-93
or seed-94 row exists. The text below is what will be recorded, with the tag object filled in. Nothing in it was
chosen from a test row: no seed-93 or seed-94 row exists, and E7's rows (seeds 91-92) were left out of every step
that chose XD.

**Registration amendment (recorded after the tag and before any 93-94 row exists).** Test seeds 93-94 confirm the
third freeze on data never used.

- *Method:* `freeze-2026121x` (commit 7eed1a4; tag object ...).
  - Algorithm 1 is XD: X240 without the decided step, p_s = 2. The margin m = 4.6 still sets the certificate and
    probing's answered questions.
  - The probing day is HG-W without attached questions (the probing day follows `decided_step`), in the
    participants' world of `FLEX_MODEL.md`, as at the second freeze.
- *Data:*
  - Each meter's power factor is drawn per hour, uniform on 0.90-0.99.
  - The test pool (651 customers, never used in development): M1, M2s, M2p and M0 on seeds 93 and 94; A1, A2s2,
    A2p and N0 on seed 93, the twins of the seed-93 M cases (the same feeders, households in place of the
    microgrids), as in `main_cases.CONFIRM`; 2 draws each. 24 cases.
  - The case check (this PC, 2026-12-13, before the tag) found 24 names and 16 distinct M cases, none equal to an
    E7 case. `phaseN.sh` repeats it on the server, together with a check that no row under `~/runs` holds a
    seed-93 or seed-94 case.
- *Runs,* all from `~/Topo_M` at the tag (`phaseN/phaseN.sh`, stage 1):
  - 8 + 0 and 6 + 0: `main_cases.py run --loads edp --pool test ... --limits mid --budget 12,2000,30000,20000
    --arms SB,XD --days 8` (and `--days 6`), which also give the builders' trees.
  - 5 + 1: the start rebuilt from exactly 120 passive hours (`day_replay.py starts cases:test:M1,M2s,M2p,M0:93,94:2:XD
    ... --days 6`, and `cases:test:A1,A2s2,A2p,N0:93:2:XD`), then the probing day from that start.
  - X240 on the same cases and points (`--arms X240`; starts `:X240`). It is the decided step's check on new data,
    reported and never used to choose.
  - A job that stops on an error is restarted once with the same command (rows resume by case). A case that fails
    twice is reported as missing, never replaced.
- *Predictions:* 1-5 unchanged (`main_cases.PREDICTIONS`), with XD as "proposed". Prediction 2's rung stays 5 + 1
  against 6 + 0.
- *Reading:*
  - As E7's amendment: MAST accuracy first (`ladder_accuracy.py` on the 5 + 1 rows with `--passive` on the 6 + 0
    rows, case by case, paired one-sided sign tests), then right paths, F1, extra lines and certificates;
    prediction 3 with `diagnostics/wrong_cert_check.py`; the fuse apart (`data_check.py fuse`); the baselines (SB,
    the best builder) beside every x + 0.
  - XD against X240 at 8 + 0, 6 + 0, 5 + 0 and 5 + 1, case by case, reported as measured. It comes with the solver
    check (node MIQPs proved or stopped) and the derived relation (XD = X240 + X240's dropped lines), which
    separates the decided step from solver noise.
  - The freeze stands whatever these rows show. If XD does worse than X240 there, the paper says so.
- *Not the confirmation:* stage 2's development rows (seeds 81-83) and E7's rows, which stay X240's confirmation.
- *Disclosed:*
  - XD was chosen after the development rows: phase M, the solver follow-up (913c436) and the check on every
    development row (93ecaa1, 76b9798), all on seeds 81-86.
  - By that check's own rule the decided step earned its place on two single cases (7 + 0 M2p_1 s83; the cable
    rows).
  - E7's M set tested identification under fixed hourly offers. The same holds here.
