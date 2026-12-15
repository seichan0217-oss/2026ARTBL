#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
scan_run=${1:-1172}
scan_output=${2:-output/mcp_isolation_1us}
for scan_config in \
 config/analysis_qtc_sums_each_end_below_mip1p6.json \
 config/analysis_qtc_sums_reject_both_high_mip1p6.json \
 config/analysis_qtc_sums_reject_both_high_mip2p0.json \
 config/analysis_qtc_sums_reject_both_high_mip3p0.json \
 config/analysis_qtc_sums_reject_both_high_sum_mip1p6.json \
 config/analysis_qtc_sums_reject_both_high_sum_mip2p0.json \
 config/analysis_qtc_sums_reject_both_high_sum_mip3p0.json; do
 echo "Running ${scan_config}"
 ./artbl "$scan_run" --from-events --analysis tof_qtc_sums \
   --analysis-config "$scan_config" --output-dir "$scan_output"
done
