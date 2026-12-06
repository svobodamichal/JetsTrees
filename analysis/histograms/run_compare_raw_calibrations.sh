#!/usr/bin/env bash

set -euo pipefail

# Validate arguments and compile/run the ROOT macro. Relative paths are
# interpreted relative to this wrapper, not to the caller's working directory.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"

usage() {
  echo "Usage: $0 [ORIG.root [HS.root [OUT_DIR [REBIN [XMIN [XMAX]]]]]]" >&2
}

resolve_path() {
  local path="$1"
  case "$path" in
    /*) printf '%s' "$path" ;;
    *)  printf '%s/%s' "$SCRIPT_DIR" "$path" ;;
  esac
}

if [[ $# -gt 6 ]]; then
  usage
  exit 1
fi

ORIG="$(resolve_path "${1:-hists_data_CalibOrig.root}")"
HS="$(resolve_path "${2:-hists_data_CalibHS.root}")"
OUT="$(resolve_path "${3:-raw_calibration_comparison}")"
REBIN="${4:-1}"
XMIN="${5:--20}"
XMAX="${6:-60}"
if [[ ! "$REBIN" =~ ^[1-9][0-9]*$ ]]; then
  echo "REBIN must be a positive integer" >&2
  exit 1
fi

for value in "$XMIN" "$XMAX"; do
  if [[ ! "$value" =~ ^-?[0-9]+([.][0-9]+)?$ ]]; then
    echo "X limits must be numbers" >&2
    exit 1
  fi
done

if ! command -v root >/dev/null; then
  echo "ROOT is not available. Run in your ROOT environment/container." >&2
  exit 1
fi

if [[ ! -f "$ORIG" || ! -f "$HS" ]]; then
  echo "Missing input: $ORIG or $HS" >&2
  exit 1
fi

# Escape paths for C++ string literals, preserving spaces and shell metacharacters.
cpp_quote() {
  local string="$1"
  string="${string//\\/\\\\}"
  string="${string//\"/\\\"}"
  printf '"%s"' "$string"
}

MACRO="$SCRIPT_DIR/compare_raw_calibrations.C"
printf 'Original: %s\nHS:       %s\nOutput:   %s\n' "$ORIG" "$HS" "$OUT"

# ACLiC compiles C++03 with the ROOT 5 toolchain, avoiding CINT execution.
root -l -b -q \
  "$MACRO+($(cpp_quote "$ORIG"),$(cpp_quote "$HS"),$(cpp_quote "$OUT"),$REBIN,$XMIN,$XMAX)"
