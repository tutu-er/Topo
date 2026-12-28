#!/bin/bash
# run.sh check | accept | build FOLDER      the case-study package from the stored runs; no search is run. About a minute.
#   check   (default) verifies every input file, makes everything again in a temporary folder and compares it with the package. Writes nothing
#   accept  the same; then, only if every check of the new files passes, prints the differences and puts the changed files in place
#   build   makes everything in FOLDER, a new folder outside the package
#   CODE   a checkout of branch exp/edp_screened_20261226 with the data in CODE/data (README.md, "Reproduce")
#   PIPE   the folder of the run archive that holds X3MB/SHA256SUMS and X3MB/jobs/{start,noord,proposed}_{F101,F34}S3M_0
#   CASES  the kept cases.json with the two cases' trees (per-case data: not in the repository; its checksum is in package.sha256)
#   PY     a python with numpy, matplotlib and gurobipy 13.0.0
set -e
K="$(cd "$(dirname "$0")" && (pwd -W 2>/dev/null || pwd))"; N="$K/../.."; T="$CODE/topology_study"; S=":"
[ -n "$WINDIR" ] && S=";"
export PYTHONPATH="$N/screened_feeders$S$N/real_feeders$S$N/remaining$S$T$S$T/experiments/node_miqp/diagnostics$S$N/diagnostics"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1 PYTHONIOENCODING=utf-8 PTID_PENALTY=p2 PTID_ETA_HOURS=120 PIPE_REPAIR=1
case "${1:-check}" in
    check|accept) ${PY:-python} -B "$K/case_study.py" "${1:-check}" "$PIPE" "$CASES" "$K";;
    build) ${PY:-python} -B "$K/case_study.py" build "$PIPE" "$2";;
    *) echo "unknown: $1 (check, accept, build FOLDER)"; exit 2;;
esac
