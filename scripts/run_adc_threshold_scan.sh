#!/usr/bin/env bash
set -euo pipefail
scan=$(cd "${1:?Usage: run_adc_threshold_scan.sh SCAN_DIR [INDEX]}" && pwd -P)
control="$scan/threshold_method"
index=${2:-${LSB_JOBINDEX:-}}
[[ $index =~ ^[1-9][0-9]*$ ]] || { echo 'A positive task index is required' >&2; exit 2; }
run=$(sed -n "${index}p" "$control/runs.list")
[[ $run =~ ^[0-9]+$ ]] || { echo "Missing run for task $index" >&2; exit 2; }
printf -v rid '%06d' "$run"
mkdir -p "$control/status" "$control/source_hashes"
rm -f "$control/status/$rid.done" "$control/status/$rid.failed"
trap 'status=$?; if ((status)); then printf "%s\n" "$status" > "$control/status/$rid.failed"; fi' EXIT
export ARTBL_PROJECT_DIR="$control/runtime"
export ARTBL_ROOT=/sw/packages/root/6.32.04
export LD_LIBRARY_PATH="$ARTBL_ROOT/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum "$scan/reference/calibration_pairs_1172.root" "$scan/$rid/adc_baseline/adc_baseline.root" > "$control/source_hashes/$rid.sha256"
"$control/runtime/build/artbl" "$run" --from-events --analysis adc_threshold_efficiency --analysis-config "$control/analysis.json" --config "$control/framework.json" --output-dir "$scan"
sha256sum --check "$control/source_hashes/$rid.sha256"
for file in adc_threshold_efficiency.root thresholds.tsv efficiency.tsv adc_threshold_ch1_ch2.png adc_threshold_ch1_ch2.pdf adc_threshold_ch5_ch6.png adc_threshold_ch5_ch6.pdf adc_threshold_ch1_ch2_linear.png adc_threshold_ch1_ch2_linear.pdf adc_threshold_ch5_ch6_linear.png adc_threshold_ch5_ch6_linear.pdf; do
    [[ -s "$scan/$rid/adc_threshold_efficiency/$file" ]] || { echo "Missing output: $rid/$file" >&2; exit 1; }
done
touch "$control/status/$rid.done"
