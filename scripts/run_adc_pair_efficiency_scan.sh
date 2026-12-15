#!/usr/bin/env bash
set -euo pipefail
scan_dir=$(cd "${1:?Usage: run_adc_pair_efficiency_scan.sh SCAN_DIR [TASK_INDEX]}" && pwd -P)
index=${2:-${LSB_JOBINDEX:-}}
[[ $index =~ ^[1-9][0-9]*$ ]] || { echo 'A positive task index is required' >&2; exit 2; }
run=$(sed -n "${index}p" "$scan_dir/config/runs.list")
[[ $run =~ ^[0-9]+$ ]] || { echo "No run for task $index" >&2; exit 2; }
printf -v rid '%06d' "$run"
export ARTBL_PROJECT_DIR="$scan_dir/runtime"
export LD_LIBRARY_PATH="/sw/packages/root/6.32.04/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cli="$scan_dir/runtime/build/artbl"
status_dir="$scan_dir/status"
mkdir -p "$status_dir"
rm -f "$status_dir/$rid.done" "$status_dir/$rid.failed"
trap 'status=$?; if ((status)); then printf "%s\n" "$status" > "$status_dir/$rid.failed"; fi' EXIT
common=("$run" --config "$scan_dir/config/framework.json" --analysis-config "$scan_dir/config/analysis.json" --decoded-dir /group/itdc/tbl/hadron_tbl/Goto/goto/output --output-dir "$scan_dir")
[[ -s "$scan_dir/$rid/events/physics/events.root" ]] || { echo "Build physical events for run $run in $scan_dir before submitting this analysis job; automatic event building is disabled." >&2; exit 2; }
"$cli" "${common[@]}" --from-events --analysis adc_baseline
"$cli" "${common[@]}" --analysis adc_baseline
"$cli" "${common[@]}" --from-events --analysis adc_baseline_pair_sums
[[ -s "$scan_dir/$rid/adc_baseline_pair_sums/efficiency.tsv" ]]
rm -f "$status_dir/$rid.failed"
touch "$status_dir/$rid.done"
