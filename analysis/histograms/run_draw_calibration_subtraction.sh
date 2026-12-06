#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
resolve_path() { case "$1" in /*) printf '%s' "$1" ;; *) printf '%s/%s' "$SCRIPT_DIR" "$1" ;; esac; }

HS_DEFAULT=false
ORIGINAL_DEFAULT=false
[[ $# -lt 1 || -z "${1:-}" ]] && HS_DEFAULT=true
[[ $# -lt 2 || -z "${2:-}" ]] && ORIGINAL_DEFAULT=true

HS="$(resolve_path "${1:-hists_data_HSCalib_raw.root}")"
ORIGINAL="$(resolve_path "${2:-hists_data_OrigCalib_raw.root}")"
OUT="$(resolve_path "${3:-calibration_subtraction}")"
REBIN="${4:-1}"
XMIN="${5:--20}"
XMAX="${6:-60}"

[[ $# -le 6 ]] || { echo "Usage: $0 [HS.root [ORIGINAL.root [OUT_DIR [REBIN [XMIN [XMAX]]]]]]" >&2; exit 1; }
[[ "$REBIN" =~ ^[1-9][0-9]*$ ]] || { echo 'REBIN must be a positive integer' >&2; exit 1; }
for value in "$XMIN" "$XMAX"; do
  [[ "$value" =~ ^-?[0-9]+([.][0-9]+)?$ ]] || { echo 'X limits must be numbers' >&2; exit 1; }
done
command -v root >/dev/null || { echo 'ROOT is not available. Run in your ROOT environment/container.' >&2; exit 1; }

cpp_quote() { local s="$1"; s="${s//\\/\\\\}"; s="${s//\"/\\\"}"; printf '"%s"' "$s"; }

# Default inputs are cached raw-count histograms. Rebuild each one only when
# missing or older than its source tree. Custom histogram arguments are never
# overwritten or regenerated.
HIST_MACRO="$SCRIPT_DIR/make_hists_data.C"
build_raw_histograms() {
  local tree="$1"
  local hist="$2"
  [[ -f "$tree" ]] || { echo "Missing source tree: $tree" >&2; exit 1; }
  if [[ ! -f "$hist" || "$tree" -nt "$hist" ]]; then
    printf 'Building raw-count histograms:\n  tree: %s\n  out:  %s\n' "$tree" "$hist"
    root -l -b -q "$HIST_MACRO($(cpp_quote "$tree"),$(cpp_quote "$hist"),false)"
  fi
}

$HS_DEFAULT && build_raw_histograms "$SCRIPT_DIR/../../trees/data_merged_HSCalib.root" "$HS"
$ORIGINAL_DEFAULT && build_raw_histograms "$SCRIPT_DIR/../../trees/data_merged_OrigCalib.root" "$ORIGINAL"
[[ -f "$HS" && -f "$ORIGINAL" ]] || { echo "Missing input: $HS or $ORIGINAL" >&2; exit 1; }

MACRO="$SCRIPT_DIR/draw_calibration_subtraction.C"
printf 'Hanseul:       %s\nSTAR original: %s\nOutput:        %s\n' "$HS" "$ORIGINAL" "$OUT"
root -l -b -q "$MACRO($(cpp_quote "$HS"),$(cpp_quote "$ORIGINAL"),$(cpp_quote "$OUT"),$REBIN,$XMIN,$XMAX)"
