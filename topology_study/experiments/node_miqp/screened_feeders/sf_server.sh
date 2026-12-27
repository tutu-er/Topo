#!/usr/bin/env bash
# The screened real feeders on the server (PLAN_SF.md). One stage at a time, each stops at the first problem:
#   bash sf_server.sh setup            the checkout ~/Topo_SF at the pinned commit (made once), inputs, solver version, disk
#   bash sf_server.sh tests            every test of the checkout, in 24 parts beside each other, and the standalone check
#   bash sf_server.sh cases            every prepared case built again here and compared with the PC's data and network
#   bash sf_server.sh launch GROUP ... only after the three have passed: the groups join the queue ~/runs/PIPE, which starts if it does not run
# This folder (~/SFin) holds the repo's screened_feeders/*.py, remaining/*.py and its tolerances, diagnostics/robustness.py, real_feeders.py, sf_base.jsonl, md5.txt.
# It writes ~/Topo_SF (new), ~/SFin/PASSED.*, ~/SFin/log and ~/runs/PIPE; nothing else. SF_IN, SF_CODE: another pair of folders beside a running one
# (group SFM2b: SFin2, Topo_SF2); SF_PAR: fewer tests at a time while runs fill the cores. SF_JOB, SF_BASE: another plan of jobs and its cases (PLAN_X3M.md: x3m_job.py, x3m_base.jsonl; PLAN_X2M.md: the same job file with SF_KIND=S2M, x2m_base.jsonl).
set -u
IN=$HOME/${SF_IN:-SFin}; CODE=$HOME/${SF_CODE:-Topo_SF}; ROOT=$HOME/runs/PIPE; PY=$HOME/miniconda3/envs/Topo311/bin/python; BRANCH=exp/edp_screened_20261226; JOB=${SF_JOB:-sf_job.py}; BASE=${SF_BASE:-sf_base.jsonl}
stop() { echo "STOP $(date -u +%FT%TZ): $*"; exit 1; }
cd "$IN" || exit 1
md5sum --quiet -c md5.txt || stop "an input differs from its md5"
export PIPE_COMMIT=$(cat commit.txt) PIPE_REPAIR=1 PTID_PENALTY=p2 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH=$CODE/topology_study:$CODE/topology_study/experiments/node_miqp/diagnostics:$IN
mkdir -p log
pinned() {
    [ "$(git -C "$CODE" rev-parse HEAD)" = "$PIPE_COMMIT" ] || stop "$CODE is not at the pinned commit"
    [ -z "$(git -C "$CODE" status --porcelain --untracked-files=no)" ] || stop "$CODE has changed files"
}
case ${1:-} in
setup)
    if [ ! -e "$CODE" ]; then
        git -C "$HOME/Topo" fetch -q origin "$BRANCH" && git -C "$HOME/Topo" worktree add --detach "$CODE" "$PIPE_COMMIT" || stop "checkout"
        ln -s "$HOME/Topo/data" "$CODE/data" && ln -s "$HOME/Topo/outputs" "$CODE/outputs" && mkdir -p "$CODE/data_external/pvgis_oviedo_2019" &&
            cp "$HOME"/Topo/data_external/pvgis_oviedo_2019/*.csv "$CODE/data_external/pvgis_oviedo_2019/" && ( cd "$CODE/topology_study/standalone" && "$PY" setup_data.py ) || stop "links or data"
    fi
    pinned
    "$PY" -c 'import gurobipy; assert gurobipy.gurobi.version() == (13, 0, 0)' || stop "gurobipy is not 13.0.0"
    [ "$(df --output=avail -BG "$HOME" | tail -1 | tr -dc 0-9)" -ge 10 ] || stop "less than 10 GB of disk"
    touch PASSED.setup; echo "SETUP PASSED $(date -u +%FT%TZ)" ;;
tests)
    pinned; cd "$CODE/topology_study" || exit 1
    ls ptid/tests/test_*.py | xargs -P ${SF_PAR:-24} -I{} sh -c 'env -u PTID_PENALTY -u PIPE_REPAIR PYTHONPATH='"$CODE"'/topology_study '"$PY"' -m pytest -q -p no:cacheprovider {} > '"$IN"'/log/$(basename {} .py).log 2>&1; echo "exit $?" >> '"$IN"'/log/$(basename {} .py).log' &
    ( cd standalone && "$PY" check_equivalence.py --quick > "$IN/log/standalone.log" 2>&1; echo "exit $?" >> "$IN/log/standalone.log" )
    wait
    n=$(ls ptid/tests/test_*.py | wc -l); bad=$(tail -qn 1 "$IN"/log/test_*.log | grep -vc "^exit 0$")
    [ "$(ls "$IN"/log/test_*.log | wc -l)" = "$n" ] && [ "$bad" = 0 ] && [ "$(tail -n 1 "$IN/log/standalone.log")" = "exit 0" ] || stop "a test failed: $(grep -L '^exit 0$' "$IN"/log/*.log | tr '\n' ' ')"
    touch "$IN/PASSED.tests"; echo "TESTS PASSED $(date -u +%FT%TZ): $n files, $(tail -qn 3 "$IN"/log/test_*.log | grep -o '[0-9]* passed' | awk '{s+=$1} END {print s}') tests" ;;
cases)
    pinned; "$PY" -B "$JOB" check "$BASE" ${SF_PAR:-24} || stop "a case differs from the PC's"
    touch PASSED.cases; echo "CASES PASSED $(date -u +%FT%TZ)" ;;
launch)
    shift; pinned
    [ $# -gt 0 ] || stop "no group named"
    for s in setup tests cases; do [ -e PASSED.$s ] || stop "the stage $s has not passed"; done
    mkdir -p "$ROOT/plan" plans
    "$PY" -B "$JOB" plan "$IN" "$CODE" plans || stop "plan"
    for g in "$@"; do [ -e "plans/$g.json" ] && [ ! -e "$ROOT/plan/$g.json" ] || stop "$g is no group or is in the queue already"; done
    for g in "$@"; do cp "plans/$g.json" "$ROOT/$g.new" && mv "$ROOT/$g.new" "$ROOT/plan/$g.json"; done
    if flock -n "$ROOT/lock" true; then
        ( cd "$ROOT" && exec nohup "$PY" -B "$IN/jobqueue.py" "$ROOT" ) >> "$ROOT/queue.log" 2>&1 < /dev/null &
        sleep 3; echo "queue started: $(pgrep -f "[j]obqueue.py $ROOT")"
    else
        echo "the running queue takes them"
    fi ;;
*) stop "setup, tests, cases or launch" ;;
esac
