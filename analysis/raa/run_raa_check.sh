#!/usr/bin/env bash
set -euo pipefail

# ------------------------------------------------------------
# Preliminary inclusive-jet R_AA using ROOT 6 in Apptainer
# Run from anywhere: bash analysis/raa/run_raa_check.sh
# ------------------------------------------------------------

# Project locations. Define paths within the project only once, then expand
# them for the host and container filesystems below.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
BASE="$(cd "${SCRIPT_DIR}/../.." && pwd -P)"
SIF="${BASE}/analysis/unfolding/roounfold.sif"

MACRO_REL="analysis/raa/raa_check.cxx"
INPUT_REL="analysis/unfolding/out_data/unfolded_data.root"
PP_DIR_REL="analysis/pp_reference"
OUT_DIR_REL="analysis/raa/out_raa"

MACRO="${BASE}/${MACRO_REL}"
INPUT="${BASE}/${INPUT_REL}"
PP_DIR="${BASE}/${PP_DIR_REL}"
OUT_DIR="${BASE}/${OUT_DIR_REL}"

# Plot settings.
MIN_PLOT_PT="5.0"

# The same project directory, as seen inside the container.
CONTAINER_BASE="/work/JetsTrees"
C_MACRO="${CONTAINER_BASE}/${MACRO_REL}"
C_INPUT="${CONTAINER_BASE}/${INPUT_REL}"
C_PP_DIR="${CONTAINER_BASE}/${PP_DIR_REL}"
C_OUT_DIR="${CONTAINER_BASE}/${OUT_DIR_REL}"

# Check required inputs before starting ROOT.
for file in "${SIF}" "${MACRO}" "${INPUT}"; do
    if [[ ! -f "${file}" ]]; then
        echo "[ERROR] Missing file: ${file}" >&2
        exit 1
    fi
done

if [[ ! -d "${PP_DIR}" ]]; then
    echo "[ERROR] Missing pp reference directory: ${PP_DIR}" >&2
    exit 1
fi

mkdir -p "${OUT_DIR}/png"

echo "------------------------------------------------------------"
echo "Preliminary inclusive-jet R_AA"
echo "Au+Au input   : ${INPUT}"
echo "pp references : ${PP_DIR}"
echo "Output        : ${OUT_DIR}"
echo "Minimum pT    : ${MIN_PLOT_PT} GeV/c"
echo "------------------------------------------------------------"

# ROOT macro arguments are paths *inside* the container.
ROOT_CALL="${C_MACRO}(\"${C_INPUT}\",\"${C_PP_DIR}\",\"${C_OUT_DIR}\",${MIN_PLOT_PT})"

# Bind the host project to /work/JetsTrees.
apptainer exec \
    --bind "${BASE}:${CONTAINER_BASE}" \
    "${SIF}" \
    root -l -b -q "${ROOT_CALL}"

echo "[DONE] Output directory: ${OUT_DIR}"
