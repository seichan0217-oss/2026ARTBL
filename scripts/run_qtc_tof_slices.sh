#!/usr/bin/env bash
# Slice saved physical-event detector pairs by opposite QTC; all includes TOF4 + MCP.
set -euo pipefail
if [[ ${1:-} == --help || $# -gt 3 ]]; then
    echo 'Usage: bash scripts/run_qtc_tof_slices.sh [RUN=1172] [GATE_WIDTH_NS=100] [PAIR=tof_1st_40mm__mcppmt|all]'
    echo 'Input/output base: output/mcp_isolation_1us (saved events; no rebuild).'
    exit 0
fi
run=${1:-1172}
width=${2:-100}
if [[ ! $run =~ ^[0-9]{1,6}$ || ! $width =~ ^[0-9]{1,5}$ ]]; then
    echo 'RUN and GATE_WIDTH_NS must be positive decimal integers (RUN may be zero).' >&2
    exit 2
fi
run=$((10#$run))
width=$((10#$width))
if ((width == 0)); then echo 'GATE_WIDTH_NS must be greater than zero.' >&2; exit 2; fi
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
printf -v run_dir '%06d' "$run"
base="output/mcp_isolation_1us/$run_dir"
pair=${3:-tof_1st_40mm__mcppmt}
names=(tof_1st_40mm tof_1st_50mm tof_2nd_50mm tof_1st_120mm mcppmt)
pairs=()
for ((a=0; a<${#names[@]}; ++a)); do
    for ((b=a+1; b<${#names[@]}; ++b)); do
        candidate="${names[a]}__${names[b]}"
        if [[ $pair == all || $pair == "$candidate" ]]; then pairs+=("$candidate"); fi
    done
done
if ((${#pairs[@]} == 0)); then echo "Unknown detector pair: $pair" >&2; exit 2; fi
# Check every requested input before writing outputs.
for candidate in "${pairs[@]}"; do
    input="$base/tof_qtc_sums/qtc_qtc/${candidate}__qtc_qtc.root"
    if [[ ! -f $input ]]; then echo "Missing saved common-pair ROOT: $input" >&2; exit 1; fi
done
root_home=/sw/packages/root/6.32.04
export LD_LIBRARY_PATH="$root_home/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
for candidate in "${pairs[@]}"; do
    input="$base/tof_qtc_sums/qtc_qtc/${candidate}__qtc_qtc.root"
    output="$base/qtc_mip_scan/other_qtc_${width}ns/$candidate"
    echo "QTC slices: $candidate; width $width ns"
    "$root_home/bin/root" -l -b -q "src/analysis/diagnostics/PlotQtcTofSlices.C(\"$input\",\"$output\",$width)"
done
if [[ $pair == all ]]; then
    slices="$base/qtc_mip_scan/other_qtc_${width}ns"
    summary="$slices/pairs_summary.tsv"
    printf 'pair\tcommon_events\tgate_slices_view0\tgate_slices_view1\tview0_zoom_pdf\tview1_zoom_pdf\n' > "$summary.tmp"
    for candidate in "${pairs[@]}"; do
        left=${candidate%%__*}
        right=${candidate#*__}
        awk -F '\t' -v pair="$candidate" -v left="$left" -v right="$right" '
            NR>1 { count[$1]+=$7; slices[$1]++ }
            END {
                if (count[0]!=count[1]) { print "Slice count mismatch: " pair > "/dev/stderr"; exit 1 }
                printf "%s\t%d\t%d\t%d\t%s/%s_gated_by_%s_zoom.pdf\t%s/%s_gated_by_%s_zoom.pdf\n", pair,count[0],slices[0],slices[1],pair,left,right,pair,right,left
            }' "$slices/$candidate/summary.tsv" >> "$summary.tmp"
    done
    mv -- "$summary.tmp" "$summary"
    for variant in full full_logz zoom zoom_logz; do
        pdfs=()
        for candidate in "${pairs[@]}"; do
            left=${candidate%%__*}
            right=${candidate#*__}
            pdfs+=("$slices/$candidate/${left}_gated_by_${right}_${variant}.pdf")
            pdfs+=("$slices/$candidate/${right}_gated_by_${left}_${variant}.pdf")
        done
        pdfunite "${pdfs[@]}" "$slices/.all_pairs_${variant}.tmp.pdf"
        mv -- "$slices/.all_pairs_${variant}.tmp.pdf" "$slices/all_pairs_${variant}.pdf"
    done
    echo "All ${#pairs[@]} pairs complete: $slices/all_pairs_zoom.pdf"
fi
