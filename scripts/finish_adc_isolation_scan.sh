#!/usr/bin/env bash
set -euo pipefail
scan=$(cd "${1:?Usage: finish_adc_isolation_scan.sh SCAN_DIR}" && pwd -P)
control="$scan/threshold_method"
export LD_LIBRARY_PATH="/sw/packages/root/6.32.04/lib:${LD_LIBRARY_PATH:-}"
sha256sum --check "$control/runtime.sha256"
"$control/runtime/build/audit_isolation_scan" "$scan" > "$control/audit_result.log" 2>&1
bash "$control/runtime/finish_adc_threshold_scan.sh" "$scan"
