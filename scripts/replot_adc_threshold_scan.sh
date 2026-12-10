#!/usr/bin/env bash
set -euo pipefail
project=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)
threshold_scan=$(cd "${1:?Usage: replot_adc_threshold_scan.sh SCAN_DIR [PARALLEL=4]}" && pwd -P)
parallel=${2:-4}
[[ $parallel =~ ^[1-9][0-9]*$ ]] || { echo 'Invalid parallel count' >&2; exit 2; }
threshold_control="$threshold_scan/threshold_method/linear_plots"
mkdir -p "$threshold_control/runtime" "$threshold_control/logs" "$threshold_control/source_hashes" "$threshold_control/status"
cp "$project/build/analyze_adc_threshold_efficiency" "$threshold_control/runtime/"
export threshold_scan threshold_control
export LD_LIBRARY_PATH="/sw/packages/root/6.32.04/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
replot_threshold_run() {
    set -euo pipefail
    local run=$1 rid dest
    [[ $run =~ ^[0-9]+$ ]] || { echo 'Invalid run number' >&2; return 2; }
    printf -v rid '%06d' "$run"
    dest="$threshold_scan/$rid/adc_threshold_efficiency"
    rm -f "$threshold_control/status/$rid.done"
    sha256sum "$dest/adc_threshold_efficiency.root" "$dest/thresholds.tsv" "$dest/efficiency.tsv" > "$threshold_control/source_hashes/$rid.sha256"
    "$threshold_control/runtime/analyze_adc_threshold_efficiency" --plots-only "$dest/adc_threshold_efficiency.root" "$dest" > "$threshold_control/logs/$rid.log" 2>&1
    sha256sum --check "$threshold_control/source_hashes/$rid.sha256" >> "$threshold_control/logs/$rid.log"
    for tag in ch1_ch2 ch5_ch6; do
        for scale in '' _linear; do
            for ext in png pdf; do [[ -s "$dest/adc_threshold_${tag}${scale}.$ext" ]] || return 1; done
        done
    done
    touch "$threshold_control/status/$rid.done"
}
export -f replot_threshold_run
xargs -P "$parallel" -n 1 bash -c 'replot_threshold_run "$1"' _ < "$threshold_scan/threshold_method/runs.list"
printf 'run\tstatus\n' > "$threshold_control/results.tsv"
while IFS= read -r run; do
    printf -v rid '%06d' "$run"
    [[ -f "$threshold_control/status/$rid.done" ]] || exit 1
    printf '%s\tok\n' "$run" >> "$threshold_control/results.tsv"
done < "$threshold_scan/threshold_method/runs.list"
touch "$threshold_control/all.done"
echo 'Both logarithmic and linear ADC threshold plots generated. Scientific ROOT/TSV hashes unchanged.'
