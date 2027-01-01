"""PROP, the adopted method: the production code, in five parts.

  identification/  Algorithm 1: the model and its score, the first tree, the search loop
  probing/         Algorithm 2: questions, weights, orders, the 24 hours, and DUAL, the one end of every probing day
  resources/       the cases (homes A, microgrids M, real feeders EDP-M), the simulator, the participants
  baselines/       the days PROP is compared with: NOORD, RAND-H, RAND-F, EXC; and the passive methods
  evaluation/      accuracy, structure, certificates, costs, and the check of a finished row

config.py holds every setting, limit and tolerance. run.py runs one case from its start tree to the evaluated row:
    python -m ptid.prop A1_0 --seed 81 --days 6
The study's older code (ptid/method, ptid/runs) keeps the earlier variants and replays their stored rows. Nothing here imports
it but two adapters outside the production path: baselines/passive.py (the passive methods are the older code's) and
resources/real_feeders.py (the reader of the real feeders' data set). CODE_GUIDE.md is the map."""
