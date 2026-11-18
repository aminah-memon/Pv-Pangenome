#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Script: pangenome_stats.sh
# Description: Generates Panacus growth curves and vg stats for P. vivax.
# ==============================================================================
# ------------------------------------------------------------------------------
# 1. Environment & Paths
# ------------------------------------------------------------------------------
# Safely handle PYTHONPATH
export PYTHONPATH="${PYTHONPATH:-}"

CACTUS_VENV="/mnt/storage9/amemon/cactus-bin-v2.9.3/venv-cactus-v2.9.3/bin/activate"
echo "==> Activating Cactus environment..."

# Safely source virtualenv under 'set -u'
set +u
# shellcheck source=/dev/null
source "${CACTUS_VENV}"
set -u

BASE_DIR="/mnt/storage9/amemon/Pvivax_Pangenome"
PIPELINE_DIR="${BASE_DIR}/Pangenome_construction/vivax_simium_cynmolgi"
OUT_DIR="${PIPELINE_DIR}/output"
STATS_DIR="${PIPELINE_DIR}/stats_panacus"

GRAPH_NAME="PvPan"
HIST_LEVELS="1,2,1,1,1"
HIST_QUANTILES="0,0,1,0.5,0.1"
THREADS=8

mkdir -p "${STATS_DIR}"

# ------------------------------------------------------------------------------
# Pre-flight Checks
# ------------------------------------------------------------------------------

mkdir -p "${STATS_DIR}/bp"
mkdir -p "${STATS_DIR}/node"

DECOMPRESSED_GFA="${STATS_DIR}/${GRAPH_NAME}.gfa"
INPUT_GFA_GZ="${OUT_DIR}/${GRAPH_NAME}.gfa.gz"
INPUT_GBZ="${OUT_DIR}/${GRAPH_NAME}.gbz"

if [ ! -f "${DECOMPRESSED_GFA}" ]; then
    echo "==> Decompressing ${INPUT_GFA_GZ} to ${DECOMPRESSED_GFA}..."
    gzip -dc "${INPUT_GFA_GZ}" > "${DECOMPRESSED_GFA}"
else
    echo "==> Found existing ${DECOMPRESSED_GFA}, skipping decompression."
fi

# ------------------------------------------------------------------------------
# Step 2a: Panacus — Base Pair (bp) Coverage & Growth
# ------------------------------------------------------------------------------
echo "=== Step 2a: Panacus Base Pair Coverage ==="
BP_DIR="${STATS_DIR}/bp"

echo "--> Calculating base pair coverage histogram (bp.hist)..."
panacus hist \
    -t "${THREADS}" \
    -c bp \
    -S \
    "${DECOMPRESSED_GFA}" > "${BP_DIR}/bp.hist"

echo "--> Calculating base pair pangenome growth table (bp.growth)..."
panacus histgrowth \
    -t "${THREADS}" \
    -c bp \
    -S \
    -l "${HIST_LEVELS}" \
    -q "${HIST_QUANTILES}" \
    "${DECOMPRESSED_GFA}" > "${BP_DIR}/bp.growth"

echo "--> Generating base pair growth curve plot (panacus_growth_bp.pdf)..."
panacus-visualize -f pdf "${BP_DIR}/bp.growth" > "${BP_DIR}/panacus_growth_bp.pdf"

# ------------------------------------------------------------------------------
# Step 2b: Panacus — Node Coverage & Growth
# ------------------------------------------------------------------------------
echo "=== Step 2b: Panacus Node Coverage ==="
NODE_DIR="${STATS_DIR}/node"

echo "--> Calculating node-level growth table (node.growth)..."
panacus histgrowth \
    -t "${THREADS}" \
    -c node \
    -S \
    -l "${HIST_LEVELS}" \
    -q "${HIST_QUANTILES}" \
    "${DECOMPRESSED_GFA}" > "${NODE_DIR}/node.growth"

echo "--> Generating node-level growth curve plot (panacus_growth_node.pdf)..."
panacus-visualize -f pdf "${NODE_DIR}/node.growth" > "${NODE_DIR}/panacus_growth_node.pdf"

# ------------------------------------------------------------------------------
# Step 2c: vg stats — Basic Graph Metrics
# ------------------------------------------------------------------------------
echo "=== Step 2c: vg stats ==="
VG_STATS_FILE="${STATS_DIR}/vg_stats.txt"

echo "--> Computing graph summary metrics using vg stats on ${INPUT_GBZ}..."
vg stats -z -s "${INPUT_GBZ}" > "${VG_STATS_FILE}"

echo "--> vg stats output preview:"
cat "${VG_STATS_FILE}"

echo "=========================================================================="
echo "Done! All stats and plots have been generated in: ${STATS_DIR}"
echo "=========================================================================="


vg stats -lz "${PIPELINE_DIR}/output/PvPan.gbz" > "${STATS_DIR}/stats_full.txt"
vg paths -x "${PIPELINE_DIR}/output/PvPan.gbz" -S PvP01_MalariaGen -E | awk '{sum += $2} END {print sum}' > "${STATS_DIR}/additional_full.txt"