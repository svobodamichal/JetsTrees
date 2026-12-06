#!/bin/bash
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INPUT="${1:-${SCRIPT_DIR}/../../trees/data_merged_HSCalib.root}"
OUTPUT="${2:-${SCRIPT_DIR}/jet_eta_phi.root}"
PT_MIN="${3:-25}"
PT_MAX="${4:-40}"

root -l -b -q "${SCRIPT_DIR}/make_jet_eta_phi.C(\"${INPUT}\",\"${OUTPUT}\",${PT_MIN},${PT_MAX})"
