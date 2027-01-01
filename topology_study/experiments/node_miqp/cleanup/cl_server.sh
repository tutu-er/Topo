#!/usr/bin/env bash
# CL81 (first folder ~/CLin) and CL8286 (~/CLin2: CL_IN=$HOME/CLin2 CL_GROUPS=CLN8286) on the server. Stages: setup, tests, launch; each stops at the first problem.
# Writes ~/CLin, two new checkouts ~/Topo_CLn (new settings) and ~/Topo_CLo (current ones), and two new groups in ~/runs/PIPE.
set -u
IN=${CL_IN:-$HOME/CLin}; GROUPS_=${CL_GROUPS:-CLN81 CLO81}; NEW=$HOME/Topo_CLn; OLD=$HOME/Topo_CLo; ROOT=$HOME/runs/PIPE; PY=$HOME/miniconda3/envs/Topo311/bin/python
stop() { echo "STOP $(date -u +%FT%TZ): $*"; exit 1; }
cd "$IN" || exit 1
md5sum --quiet -c md5.txt || stop "an input differs from its md5"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
pinned() {
    [ "$(git -C "$1" rev-parse HEAD)" = "$(cat "$IN/commit_$2.txt")" ] || stop "$1 is not at its commit"
    [ -z "$(git -C "$1" status --porcelain --untracked-files=no)" ] || stop "$1 has changed files"
}
make() {
    [ -e "$1" ] && return
    git -C "$HOME/Topo" worktree add --detach "$1" "$(cat "$IN/commit_$2.txt")" && ln -s "$HOME/Topo/data" "$1/data" && ln -s "$HOME/Topo/outputs" "$1/outputs" &&
        mkdir -p "$1/data_external/pvgis_oviedo_2019" && cp "$HOME"/Topo/data_external/pvgis_oviedo_2019/*.csv "$1/data_external/pvgis_oviedo_2019/" &&
        ( cd "$1/topology_study/standalone" && "$PY" setup_data.py ) || stop "checkout $1"
}
case ${1:-} in
setup)
    git -C "$HOME/Topo" fetch -q "$IN/clean.bundle" exp/probing_cleanup_20261227 || stop "bundle"
    make "$NEW" new; pinned "$NEW" new; [ ! -e commit_old.txt ] || { make "$OLD" old; pinned "$OLD" old; }
    "$PY" -c 'import gurobipy; assert gurobipy.gurobi.version() == (13, 0, 0)' || stop "gurobipy is not 13.0.0"
    [ "$(df --output=avail -BG "$HOME" | tail -1 | tr -dc 0-9)" -ge 10 ] || stop "less than 10 GB of disk"
    touch PASSED.setup; echo "SETUP PASSED $(date -u +%FT%TZ)" ;;
tests)
    pinned "$NEW" new; mkdir -p log; cd "$NEW/topology_study" || exit 1
    ls ptid/tests/test_*.py | xargs -P 24 -I{} sh -c 'env -u PTID_PENALTY PYTHONPATH='"$NEW"'/topology_study '"$PY"' -m pytest -q -p no:cacheprovider {} > '"$IN"'/log/$(basename {} .py).log 2>&1; echo "exit $?" >> '"$IN"'/log/$(basename {} .py).log'
    n=$(ls ptid/tests/test_*.py | wc -l); bad=$(tail -qn 1 "$IN"/log/test_*.log | grep -vc "^exit 0$")
    [ "$(ls "$IN"/log/test_*.log | wc -l)" = "$n" ] && [ "$bad" = 0 ] || stop "a test failed: $(grep -L '^exit 0$' "$IN"/log/test_*.log | tr '\n' ' ')"
    touch "$IN/PASSED.tests"; echo "TESTS PASSED $(date -u +%FT%TZ): $n files, $(tail -qn 3 "$IN"/log/test_*.log | grep -o '[0-9]* passed' | awk '{s+=$1} END {print s}') tests" ;;
launch)
    pinned "$NEW" new; [ ! -e commit_old.txt ] || pinned "$OLD" old
    for s in setup tests; do [ -e PASSED.$s ] || stop "the stage $s has not passed"; done
    mkdir -p plans; PYTHONPATH=$IN "$PY" -B cl_job.py plan "$IN" "$NEW" "$OLD" plans || stop "plan"
    for g in $GROUPS_; do [ ! -e "$ROOT/plan/$g.json" ] && [ ! -e "$ROOT/$g" ] || stop "$g exists already"; done
    for g in $GROUPS_; do cp "plans/$g.json" "$ROOT/$g.new" && mv "$ROOT/$g.new" "$ROOT/plan/$g.json"; done
    if flock -n "$ROOT/lock" true; then
        ( cd "$ROOT" && exec nohup "$PY" -B "$IN/jobqueue.py" "$ROOT" ) >> "$ROOT/queue.log" 2>&1 < /dev/null &
        sleep 3; echo "queue started: $(pgrep -f "[j]obqueue.py $ROOT")"
    else
        echo "the running queue takes them"
    fi ;;
*) stop "setup, tests or launch" ;;
esac
