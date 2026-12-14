#!/bin/bash
# Phase O's wrong-cert check, one process per file. The queue's o_wrong ran the same command over the 52 files one
# after another, each file waiting for its slowest case; same code (~/Topo_O at 49e9c13), same data, same options.
# Files o_wrong finished (a "== FILE:" header in o_wrong_part1.log) are not run again. Output: ~/runs/O/wrong_NAME.txt
# per file; at the end "phaseO: all done" in phaseO.log (the owner's watcher then copies the rows and outputs).
cd /home/ubuntu/Topo_O/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/home/ubuntu/Topo_O/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
O=/home/ubuntu/runs/O
finished=$(grep -o '^== [^:]*' $O/o_wrong_part1.log | cut -c4-)
for f in $(ls $O/o_8d_*.jsonl $O/o_6d_*.jsonl $O/starts_o_*.jsonl $O/o_x5_*.jsonl 2>/dev/null | grep -v failed); do
    grep -qxF "$f" <<< "$finished" || echo "$f"
done > $O/wrong_todo.txt
echo "$(date -u '+%F %T') wrong_par.sh: $(wc -l < $O/wrong_todo.txt) files left, 12 at a time, 5 workers each" >> $O/phaseO.log
one() {
    local out=$O/wrong_$(basename "$1" .jsonl).txt
    python -B experiments/node_miqp/diagnostics/wrong_cert_check.py "$1" --workers 5 > "$out" 2>&1
    echo "exit $?" >> "$out"
}
export -f one; export O
xargs -P 12 -I{} bash -c 'one {}' < $O/wrong_todo.txt
bad=$(grep -L '^exit 0$' $O/wrong_*.txt | xargs -r -n1 basename | tr '\n' ' ')
echo "$(date -u '+%F %T') phaseO: all done (o_wrong finished by wrong_par.sh; ${bad}failed)" >> $O/phaseO.log
