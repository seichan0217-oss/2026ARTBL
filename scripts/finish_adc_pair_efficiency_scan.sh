#!/usr/bin/env bash
set -euo pipefail
scan_dir=$(cd "${1:?Usage: finish_adc_pair_efficiency_scan.sh SCAN_DIR}" && pwd -P)
expected=$(wc -l < "$scan_dir/config/runs.list")
completed=$(find "$scan_dir/status" -name '[0-9]*.done' -type f | wc -l)
if ((completed != expected)); then
  printf 'Incomplete scan: %d/%d runs. See %s/status and logs.\n' "$completed" "$expected" "$scan_dir" >&2
  exit 1
fi
export ARTBL_PROJECT_DIR="$scan_dir/runtime"
export LD_LIBRARY_PATH="/sw/packages/root/6.32.04/lib:${LD_LIBRARY_PATH:-}"
sha256sum --check "$scan_dir/reference/SHA256SUMS"
"$scan_dir/runtime/build/audit_adc_pair_efficiency_scan" "$scan_dir"
"$scan_dir/runtime/build/artbl" map "$scan_dir/config/positions.tsv" --input-dir "$scan_dir" --efficiency-subdir adc_baseline_pair_sums --output-dir "$scan_dir/map" --series ac:1 --series ac:2
touch "$scan_dir/status/map.done"
