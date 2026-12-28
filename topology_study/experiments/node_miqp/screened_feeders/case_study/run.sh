#!/bin/bash
# run.sh all | settings | collect | table | figure | verify      the case-study package from the stored runs; no search is run. About a minute.
#   CODE   a checkout of branch exp/edp_screened_20261226 with the data in CODE/data (README.md, "Reproduce")
#   PIPE   the folder of the run archive that holds X3MB/jobs/{start,noord,proposed}_{F101,F34}S3M_0
#   CASES  where the two cases' trees are kept (per-case data: not in the repository)
#   PY     a python with numpy, matplotlib and gurobipy 13.0.0
set -e
K="$(cd "$(dirname "$0")" && (pwd -W 2>/dev/null || pwd))"; N="$K/../.."; T="$CODE/topology_study"; S=":"
[ -n "$WINDIR" ] && S=";"
export PYTHONPATH="$N/screened_feeders$S$N/real_feeders$S$N/remaining$S$T$S$T/experiments/node_miqp/diagnostics$S$N/diagnostics"
export RF_MIRROR="${RF_MIRROR:-$PIPE/..}" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1 PYTHONIOENCODING=utf-8 PTID_PENALTY=p2 PTID_ETA_HOURS=120 PIPE_REPAIR=1
mkdir -p "$RF_MIRROR/RFX"          # keeps each case's noise variance; computed the first time
run() { ${PY:-python} -B "$K/case_study.py" "$@"; }
one() { case $1 in settings) run settings "$K";; collect) run collect "$PIPE" "$CASES";; table) run table "$CASES" "$K";; figure) run figure "$CASES" "$K";; verify) run verify "$PIPE" "$CASES" "$K";; *) echo "unknown step $1"; exit 2;; esac; }
if [ "${1:-all}" = all ]; then for s in settings collect table figure verify; do one $s; done; else one "$1"; fi
