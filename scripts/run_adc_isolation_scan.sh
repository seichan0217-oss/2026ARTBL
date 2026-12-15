#!/usr/bin/env bash
# Rebuild selected physics events before evaluating the fixed-pedestal threshold.
set -euo pipefail
scan=$(cd "${1:?Usage: run_adc_isolation_scan.sh SCAN_DIR [WORKER NWORKERS | --run RUN]}" && pwd -P)
control="$scan/threshold_method"
if [[ ${2:-} != --run ]]; then
    worker=${2:-${LSB_JOBINDEX:-}}
    workers=${3:-4}
    [[ $worker =~ ^[1-9][0-9]*$ && $workers =~ ^[1-9][0-9]*$ ]] || { echo 'Positive worker indices are required' >&2; exit 2; }
    (( worker <= workers )) || { echo 'Worker exceeds worker count' >&2; exit 2; }
    index=0
    failures=0
    while IFS= read -r run; do
        ((index+=1))
        if (( (index-1)%workers != worker-1 )); then continue; fi
        if ! bash "$0" "$scan" --run "$run"; then ((failures+=1)); fi
    done < "$control/runs.list"
    ((failures==0))
    exit
fi
run=${3:?Missing run}
[[ $run =~ ^[0-9]+$ ]] || { echo 'Invalid run' >&2; exit 2; }
printf -v rid '%06d' "$run"
mkdir -p "$control/status" "$control/source_hashes" "$scan/$rid"
if [[ -f "$control/status/$rid.done" && ! -f "$control/status/$rid.failed" ]]; then
    sha256sum --check "$control/source_hashes/$rid.sha256"
    exit
fi
trap 'status=$?; if ((status)); then printf "%s\n" "$status" > "$control/status/$rid.failed"; fi' EXIT
rm -f "$control/status/$rid.failed"
export ARTBL_PROJECT_DIR="$control/runtime"
export ARTBL_ROOT=/sw/packages/root/6.32.04
export LD_LIBRARY_PATH="$ARTBL_ROOT/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
IFS=$'\t' read -r amaneq rayraw < <(awk -F '\t' -v run="$run" '$1==run {print $2 "\t" $3}' "$control/input_manifest.tsv")
[[ -f "$amaneq" && -f "$rayraw" ]] || { echo "Missing decoded input for $run" >&2; exit 2; }
mapfile -t build_arguments < "$control/build_arguments.txt"
printf 'Run %s; MCP symmetric isolation; rebuilding events\n' "$rid"
"$control/runtime/build/build_events" "$amaneq" "$rayraw" "$scan/$rid/events/physics" "${build_arguments[@]}" > "$scan/$rid/build_events.log" 2>&1
"$control/runtime/build/artbl" "$run" --from-events --analysis adc_baseline,adc_threshold_efficiency --config "$control/framework.json" --analysis-config "$control/analysis.json" --output-dir "$scan"
for name in adc_threshold_efficiency.root thresholds.tsv efficiency.tsv; do
    [[ -s "$scan/$rid/adc_threshold_efficiency/$name" ]]
done
sha256sum "$scan/reference/calibration_pairs_1172.root" "$scan/$rid/events/physics/events.root" "$scan/$rid/adc_baseline/adc_baseline.root" > "$control/source_hashes/$rid.sha256"
touch "$control/status/$rid.done"
echo "Run $rid completed"
