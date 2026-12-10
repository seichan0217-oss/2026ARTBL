#!/usr/bin/env bash
set -euo pipefail
scan=$(cd "${1:?Usage: plot_adc_pair_efficiency_scan.sh SCAN_DIR [INDEX]}" && pwd -P)
control="$scan/plotting"
index=${2:-${LSB_JOBINDEX:-}}
[[ $index =~ ^[1-9][0-9]*$ ]] || { echo 'A positive task index is required' >&2; exit 2; }
run=$(sed -n "${index}p" "$control/runs.list")
[[ $run =~ ^[0-9]+$ ]] || { echo "Missing run for index $index" >&2; exit 2; }
printf -v rid '%06d' "$run"
dest="$scan/$rid/adc_baseline_pair_sums"
mkdir -p "$control/status" "$control/source_hashes"
rm -f "$control/status/$rid.done" "$control/status/$rid.failed"
trap 'status=$?; if ((status)); then printf "%s\n" "$status" > "$control/status/$rid.failed"; fi' EXIT
export LD_LIBRARY_PATH="/sw/packages/root/6.32.04/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
inputs=("$dest/adc_baseline_pair_sums.root" "$dest/adc_pair_alignment.root" "$dest/adc_baseline_pair_sums.tsv" "$dest/calibration.tsv" "$dest/efficiency.tsv")
sha256sum "${inputs[@]}" > "$control/source_hashes/$rid.sha256"
"$control/runtime/analyze_adc_baseline_pairs" --plots-only "$dest/adc_baseline_pair_sums.root" "$dest"
sha256sum --check "$control/source_hashes/$rid.sha256"
while IFS= read -r stem; do
    for ext in png pdf; do [[ -s "$dest/$stem.$ext" ]] || { echo "Missing $dest/$stem.$ext" >&2; exit 1; }; done
done < "$control/figure_stems.list"
touch "$control/status/$rid.done"
printf 'Run %s: 10 PNG + 10 PDF; all scientific ROOT/TSV inputs unchanged.\n' "$rid"
