"""The checks that every stored run must pass before a table may use it, in plain Python (no case code, no solver, no numpy).

  settings      the exact configuration of every experiment group, and the check of one record against it
  values        the registered values of the evidence V = m psi, and the unique name of an experiment
  dual          the day end's rule on the full-precision scores
  economics     money, energy, participants, the hour's cap; the spend ratio
  tolerances    the numerical tolerances, apart from the decision margins
  rows          the rows of the production package (ptid/prop): what each must record, and which may be read together; the reader is ../evidence/rows.py
The certificates' definition is in ../certificates/certificates.py.

Run from node_miqp:  python -B -m validation RUNS            all checks over the whole archive (about half a minute)
                     python -B -m pytest validation          the tests (or python -B validation/test_validation.py)"""
