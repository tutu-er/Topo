#!/usr/bin/env bash
# P1.3, seeds 82-86. Pin both the driver and the reused stage-1 helpers.
set -eo pipefail
cd "$(dirname "$0")"
here=$PWD
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate Topo311
set -u
mode=${1:-gates}
dir=${2:-P13S82to86}
[[ "$mode" = gates || "$mode" = run || "$mode" = all ]]
[[ "$dir" =~ ^P13S82to86(_[0-9]+)?$ ]]
out="$HOME/runs/$dir"
if [[ "$mode" != run ]]; then
    [[ ! -e "$out" ]]
else
    [[ -s "$out/gates.json" && ! -e "$out/launch.json" ]]
fi
sha256sum -c scripts.sha256
python -B "$here/stage2.py" "$mode" --out "$out" --slots 56
