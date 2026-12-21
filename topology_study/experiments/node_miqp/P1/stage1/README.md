# P1.3 seed 81

Use the experiment approval in 14334141 and the production checkout at fbe496d0.
Only the scheduler, audits and report live here. All policy code stays at that
commit, including the registered RAND repair and WGT limits. The run needs
the existing P1Min, runs/OFC and runs/P1M files on the study machine.

Place these scripts in a fresh directory on the instance. From the directory
run `sha256sum *.py launch.sh > scripts.sha256` and verify the manifest against
the source. Use `bash launch.sh gates`, inspect the settings and G2 fingerprints,
then `bash launch.sh run`. The optional second argument names a fresh run
directory such as P13S81_2. The scheduler keeps existing data intact and
refuses to launch twice. A PAUSE file stops new days after active jobs finish.
Do not restart partial jobs as a fresh cohort.

G2 uses the 24 logged hours of A2p_0 and M2p_0 for each of four policies.
It checks the production reading streams, gains, exogenous data and initial
conditions on replay. It does not re-optimize those orders. G1 checks all
128 jobs, with 15 verified day records reused and 128 fresh DUAL evaluations.
The report uses the final DUAL tree. It averages repetitions within a case,
then pairs the A and M twins by layout and draw. Interpretation of intervals
on this single development seed is descriptive. There is no second stage in
this launcher.
