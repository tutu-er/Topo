#!/usr/bin/env bash
# Run once on the dedicated study host. Preserve failed jobs as well as successful ones.
set -eu
cd "$(dirname "$0")"
name="${1:-P13S82to86}"
[[ "$name" =~ ^P13S82to86(_[0-9]+)?$ ]]
result="$HOME/runs/$name"
test -f "$result/gates.json"
test ! -e "$result/launch.json"
test ! -e "$result/exit.status"
test ! -e "$name.tar.gz"
test "$(cat /sys/devices/virtual/dmi/id/board_asset_tag)" = "$2"
exec 9>"$result/.lock"
flock -n 9
rc=0
bash launch2.sh run "$name" > run.log 2>&1 || rc=$?
date -u
echo "Stage 2 exit $rc"
printf '%s\n' "$rc" > "$result/exit.status"
cp run.log "$result/run.log"
if tar -C "$HOME/runs" -czf "$name.tar.gz" "$name"; then
    sha256sum "$name.tar.gz" > "$name.tar.gz.sha256"
fi
date -u
echo "Archive check finished. Hold for collection."
sleep 1200
if [[ -f ARM_IDLE_STOP && ! -e HOLD && -z "$(who)" ]] &&
   ! pgrep -u ubuntu -x 'python[0-9.]*|gurobi[^ ]*' >/dev/null &&
   [[ "$(cat /sys/devices/virtual/dmi/id/board_asset_tag)" = "$2" ]]; then
    echo "Idle and dedicated. Stopping instance via guest shutdown."
    sudo -n shutdown -h now
else
    echo "Automatic stop withheld. Inspect the host."
fi
exit "$rc"
