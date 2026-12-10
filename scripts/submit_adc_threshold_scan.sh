#!/usr/bin/env bash
set -euo pipefail
scan=$(cd "${1:?Usage: submit_adc_threshold_scan.sh SCAN_DIR}" && pwd -P)
control="$scan/threshold_method"
queue=${ARTBL_SCAN_QUEUE:-a}
parallel=${ARTBL_SCAN_PARALLEL:-4}
[[ $parallel =~ ^[1-9][0-9]*$ ]] || { echo 'Invalid parallel count' >&2; exit 2; }
indices=();index=0
while IFS= read -r run; do
    ((index+=1));printf -v rid '%06d' "$run"
    if [[ ! -f "$control/status/$rid.done" ]]; then indices+=("$index"); fi
done < "$control/runs.list"
if ((${#indices[@]}==0)); then exec "$control/runtime/finish_adc_threshold_scan.sh" "$scan"; fi
indices_text=$(IFS=,; printf '%s' "${indices[*]}")
submission=$(bsub -q "$queue" -n 1 -R 'rusage[mem=2000]' -J "ac_threshold[$indices_text]%$parallel" -o "$control/logs/threshold.%I.out" -e "$control/logs/threshold.%I.err" "$control/runtime/run_adc_threshold_scan.sh" "$scan")
printf '%s\n' "$submission" | tee "$control/logs/array_submission.txt"
[[ $submission =~ \<([0-9]+)\> ]] || { echo 'Cannot identify job ID' >&2; exit 1; }
job_id=${BASH_REMATCH[1]}
bsub -q "$queue" -n 1 -w "ended($job_id)" -J ac_threshold_map -o "$control/logs/map.out" -e "$control/logs/map.err" "$control/runtime/finish_adc_threshold_scan.sh" "$scan" | tee "$control/logs/map_submission.txt"
