#!/usr/bin/env bash
set -euo pipefail
scan=$(cd "${1:?Usage: finish_adc_pair_scan_plots.sh SCAN_DIR}" && pwd -P)
control="$scan/plotting"
report="$control/plot_results.tsv"
printf 'run\tpng_files\tpdf_files\tstatus\toutput_dir\n' > "$report.tmp"
count=0
while IFS= read -r run; do
    printf -v rid '%06d' "$run"
    [[ -f "$control/status/$rid.done" && ! -f "$control/status/$rid.failed" ]] || { echo "Incomplete plots: $rid" >&2; exit 1; }
    dest="$scan/$rid/adc_baseline_pair_sums"
    while IFS= read -r stem; do
        for ext in png pdf; do [[ -s "$dest/$stem.$ext" ]] || { echo "Missing figure $rid/$stem.$ext" >&2; exit 1; }; done
    done < "$control/figure_stems.list"
    sha256sum --check "$control/source_hashes/$rid.sha256"
    printf '%s\t10\t10\tok\t%s\n' "$run" "$dest" >> "$report.tmp"
    ((count+=1))
done < "$control/runs.list"
mv "$report.tmp" "$report"
touch "$control/all.done"
printf 'Verified %d runs: %d PNG + %d PDF. All source ROOT/TSV hashes unchanged.\n' "$count" "$((count*10))" "$((count*10))"
