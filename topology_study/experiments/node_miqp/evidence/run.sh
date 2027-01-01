#!/bin/bash
# run.sh check | accept      the evidence package from the stored runs; no search and no run is made. About three minutes.
#   check    (default) makes the readings, tables, text and figures again in a temporary folder and compares every file with the package. Changes nothing
#   accept   the same, then puts the new files in place and prints which ones changed
#   RUNS     the run archive (PIPE, PAPER, SF, X2M, X3M, LONG, P13 ..., and EVID with its kept readings)
#   CODE     a checkout of commit fbe496d with its data; CODE_SF: one of branch exp/edp_screened_20261226 (screened feeders)
#   PY       a python with numpy, matplotlib and gurobipy 13.0.0
# evidence.py and figures.py can be run by themselves on the kept readings: their first lines say how.
set -e
H="$(cd "$(dirname "$0")" && (pwd -W 2>/dev/null || pwd))"; N="$H/.."; mode="${1:-check}"; S=":"; [ -n "$WINDIR" ] && S=";"
[ "$mode" = check ] || [ "$mode" = accept ] || { echo "unknown: $mode (check, accept)"; exit 2; }
W="$(mktemp -d)"; W="$(cd "$W" && (pwd -W 2>/dev/null || pwd))"; trap 'rm -rf "$W"' EXIT; mkdir "$W/read" "$W/new"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1 PYTHONIOENCODING=utf-8 PTID_PENALTY=p2
main="$N/remaining$S$N$S$CODE/topology_study$S$CODE/topology_study/experiments/node_miqp/diagnostics$S$N/diagnostics$S$N/../../paper/scripts"
real="$N/screened_feeders$S$N$S$N/real_feeders$S$N/remaining$S$CODE_SF/topology_study$S$CODE_SF/topology_study/experiments/node_miqp/diagnostics$S$N/diagnostics$S$N/../../paper/scripts"
# 1 the readings, each from the runs themselves
PYTHONPATH="$main" ${PY:-python} -B "$H/adopted.py" "$RUNS" "$W/read/adopted.json" > "$W/adopted.log" & b=$!
PYTHONPATH="$real" ${PY:-python} -B "$H/support.py" "$RUNS/PIPE" "$W/read/support.json" 4 > "$W/support.log" & c=$!
wait $b || { cat "$W/adopted.log"; exit 1; }
PYTHONPATH="$main" ${PY:-python} -B "$H/check_ends.py" "$RUNS" "$RUNS/EVID/facts" "$W/read/ends.json" "$W/read" || { wait; exit 1; }          # the days against the list just made
wait $c || { tail -20 "$W/support.log"; exit 1; }
bad=0
for f in ends adopted support; do
    if cmp -s "$W/read/$f.json" "$RUNS/EVID/$f.json"; then echo "same  EVID/$f.json"; elif [ "$mode" = accept ]; then cp "$W/read/$f.json" "$RUNS/EVID/$f.json"; echo "new   EVID/$f.json"; else echo "OTHER EVID/$f.json"; bad=1; fi
done
[ $bad = 0 ] || { echo "the readings changed: look at them, then accept"; exit 1; }
# 2 tables and text; 3 figures
PYTHONPATH="$real" ${PY:-python} -B "$H/evidence.py" make "$RUNS" "$W/new"
PYTHONPATH="$real" ${PY:-python} -B "$H/figures.py" data "$RUNS" "$W/new" > /dev/null
PYTHONPATH="$real" ${PY:-python} -B "$H/figures.py" draw "$W/new"
(cd "$RUNS/EVID" && sha256sum ends.json adopted.json support.json facts/*.json | sed 's/ \*/  /; s/  /  EVID\//') > "$W/new/package.sha256"
(cd "$W/new" && sha256sum figdata/*_trees.json | sed 's/ \*/  /') >> "$W/new/package.sha256"
# 4 against the package
for f in $(cd "$W/new" && find . -type f | sed 's/^\.\///' | sort); do
    if cmp -s "$W/new/$f" "$H/$f"; then n=$((n+1)); elif [ "$mode" = accept ]; then mkdir -p "$(dirname "$H/$f")"; cp "$W/new/$f" "$H/$f"; echo "new   $f"; else echo "OTHER $f"; bad=1; fi
done
for f in $(cd "$H" && find tables figures figdata -type f 2>/dev/null); do [ -f "$W/new/$f" ] || { echo "not made any more: $f"; bad=1; }; done
echo "${n:-0} files the same"
[ $bad = 0 ] && echo "EVIDENCE $mode PASSED" || { echo "EVIDENCE CHECK FAILED"; exit 1; }
