#!/usr/bin/env bash
set -euo pipefail
scan_dir=$(cd "${1:?Usage: submit_adc_pair_efficiency_scan.sh SCAN_DIR}" && pwd -P)
queue=${ARTBL_SCAN_QUEUE:-a}
parallel=${ARTBL_SCAN_PARALLEL:-4}
[[ $parallel =~ ^[1-9][0-9]*$ ]] || { echo 'Invalid parallel count' >&2; exit 2; }
indices=()
index=0
while IFS= read -r run; do
  ((index+=1))
  printf -v rid '%06d' "$run"
  if [[ ! -f "$scan_dir/status/$rid.done" ]]; then indices+=("$index"); fi
done < "$scan_dir/config/runs.list"
if ((${#indices[@]}==0)); then exec "$scan_dir/runtime/scripts/finish_adc_pair_efficiency_scan.sh" "$scan_dir"; fi
indices_text=$(IFS=,; printf '%s' "${indices[*]}")
submission=$(bsub -q "$queue" -n 1 -R 'rusage[mem=2000]' -J "ac_pair_scan[$indices_text]%$parallel" -o "$scan_dir/logs/scan.%I.out" -e "$scan_dir/logs/scan.%I.err" "$scan_dir/runtime/scripts/run_adc_pair_efficiency_scan.sh" "$scan_dir")
printf '%s\n' "$submission"
[[ $submission =~ \<([0-9]+)\> ]] || { echo 'Cannot identify LSF job ID' >&2; exit 1; }
job_id=${BASH_REMATCH[1]}
bsub -q "$queue" -n 1 -w "ended($job_id)" -J ac_pair_map -o "$scan_dir/logs/map.out" -e "$scan_dir/logs/map.err" "$scan_dir/runtime/scripts/finish_adc_pair_efficiency_scan.sh" "$scan_dir"
