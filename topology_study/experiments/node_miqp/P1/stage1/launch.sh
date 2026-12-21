#!/usr/bin/env bash
# One instance, stage 1 only. The project checkout is read-only to this launcher.
set -eo pipefail
cd "$(dirname "$0")"
here=$PWD
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate Topo311
set -u
mode=${1:-gates}
dir=${2:-P13S81}
[[ "$mode" = gates || "$mode" = run || "$mode" = all ]]
[[ "$dir" =~ ^P13S81(_[0-9]+)?$ ]]
out="$HOME/runs/$dir"
if [[ "$mode" != run ]]; then
    [[ ! -e "$out" ]]
else
    [[ -s "$out/gates.json" && ! -e "$out/launch.json" ]]
fi
sha256sum -c scripts.sha256
python -B "$here/stage1.py" "$mode" --out "$out" --slots 56
