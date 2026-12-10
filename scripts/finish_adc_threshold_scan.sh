#!/usr/bin/env bash
set -euo pipefail
scan=$(cd "${1:?Usage: finish_adc_threshold_scan.sh SCAN_DIR}" && pwd -P)
control="$scan/threshold_method"
export LD_LIBRARY_PATH="/sw/packages/root/6.32.04/lib:${LD_LIBRARY_PATH:-}"
report="$control/threshold_results.tsv.tmp"
first=1
while IFS= read -r run; do
    printf -v rid '%06d' "$run"
    [[ -f "$control/status/$rid.done" && ! -f "$control/status/$rid.failed" ]] || { echo "Incomplete threshold analysis: $rid" >&2; exit 1; }
    sha256sum --check "$control/source_hashes/$rid.sha256"
    table="$scan/$rid/adc_threshold_efficiency/thresholds.tsv"
    if ((first)); then printf 'run\t' > "$report"; head -n 1 "$table" >> "$report"; first=0; fi
    awk -v run="$run" 'NR>1 {print run "\t" $0}' "$table" >> "$report"
done < "$control/runs.list"
# All runs share the same pedestal entries, P/C, quantile and threshold.
awk -F '\t' 'NR>1 {key=$2 "," $3; value=$4 FS $5 FS $6 FS $7; if(key in ref && ref[key]!=value) exit 1; ref[key]=value; count[key]++} END {if(count["1,2"]!=115 || count["5,6"]!=115) exit 1}' "$report"
mv "$report" "$control/threshold_results.tsv"
map="$control/runtime/build/plot_efficiency_map"
common=(--input-dir "$scan" --efficiency-subdir adc_threshold_efficiency --series ac:1 --series ac:2 --stat-errors --hist-x-range -4 4 --hist-y-range -4 4)
"$map" "$control/positions_all.tsv" "${common[@]}" --output-dir "$control/maps_all"
"$map" "$control/positions_ac60_edges.tsv" "${common[@]}" --output-dir "$control/maps_ac60_edges"
sha256sum --check "$control/reference.sha256"
touch "$control/all.done"
echo 'Threshold efficiency: 115 runs and both maps completed.'
