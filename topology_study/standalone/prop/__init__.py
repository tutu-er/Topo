"""PROP, the adopted method: the production code, in five parts.

  identification/  Algorithm 1: the model and its score, the first tree, the search loop
  probing/         Algorithm 2: questions, weights, orders, the 24 hours, and DUAL, the one end of every probing day
  resources/       the cases (homes A, microgrids M, real feeders EDP-M), the simulator, the participants
  baselines/       the days PROP is compared with: NOORD, RAND-H, RAND-F, EXC; and the passive methods
  evaluation/      accuracy, structure, certificates, costs, and the check of a finished row

config.py holds every setting, limit and tolerance. run.py runs one case from its start tree to the evaluated row:
    python -m prop A1_0 --seed 81 --days 6
This copy was made by make_standalone.py from the repository's ptid/prop, without the passive methods and the real feeders,
which need the study's older code."""
