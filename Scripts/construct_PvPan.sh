#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Pipeline: Construct P. vivax Pangenome using Minigraph-Cactus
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
GENOMES_DIR="${BASE_DIR}/genomes/vivax_simium_cynmolgi"

OUT_DIR="${PIPELINE_DIR}/output"
JOBSTORE="${PIPELINE_DIR}/jobstore"
TMP_DIR="${PIPELINE_DIR}/tmp"
SEQFILE="${PIPELINE_DIR}/Pv.seqfile"
LOGFILE="${PIPELINE_DIR}/cactus_run.log"

REF_NAME="PvivaxP01_v2"
OUT_NAME="PvPan"

CONS_CORES=8
MG_MEMORY="64G"

# Create clean working directories
mkdir -p "${PIPELINE_DIR}"
mkdir -p "${OUT_DIR}"
mkdir -p "${TMP_DIR}"

# ------------------------------------------------------------------------------
# 2. Checkpoint & Jobstore Handling
# ------------------------------------------------------------------------------
# If restarting an interrupted run, keep jobstore and add the --restart flag.
# If starting fresh, ensure the jobstore folder is wiped clean.
RESTART_FLAG=()
if [ -d "${JOBSTORE}" ] && [ -f "${JOBSTORE}/files/shared/config.pickle" ]; then
    echo "==> Found existing valid jobstore. Resuming interrupted run..."
    RESTART_FLAG=("--restart")
else
    echo "==> Starting fresh run. Cleaning up any incomplete jobstore..."
    rm -rf "${JOBSTORE}"
fi

# ------------------------------------------------------------------------------
# 3. Generate seqFile
# ------------------------------------------------------------------------------
echo "==> Generating seqfile from ${GENOMES_DIR}..."
rm -f "${SEQFILE}"

for f in "${GENOMES_DIR}"/*.{fa,fasta,fna,fa.gz,fasta.gz,fna.gz}; do
    [ -e "$f" ] || continue
    name=$(basename "$f" | sed -E 's/\.(fasta|fna|fa)(\.gz)?$//')
    printf "%s\t%s\n" "$name" "$f" >> "${SEQFILE}"
done

echo "==> seqFile created at: ${SEQFILE}"
cat "${SEQFILE}"

# Verify reference exists in seqfile
if ! grep -q "^${REF_NAME}[[:space:]]" "${SEQFILE}"; then
    echo "Error: Reference '${REF_NAME}' was not found in ${SEQFILE}" >&2
    exit 1
fi

# ------------------------------------------------------------------------------
# 4. Run Minigraph-Cactus
# ------------------------------------------------------------------------------
echo "==> Starting cactus-pangenome..."

cactus-pangenome \
    "${JOBSTORE}" \
    "${SEQFILE}" \
    --outDir "${OUT_DIR}" \
    --outName "${OUT_NAME}" \
    --reference "${REF_NAME}" \
    --vcfReference "${REF_NAME}" \
    --vcf \
    --filter 2 \
    --haplo \
    --giraffe clip filter \
    --viz \
    --odgi \
    --chrom-vg clip filter \
    --chrom-og \
    --gbz clip filter full \
    --gfa clip full \
    --consCores "${CONS_CORES}" \
    --mgMemory "${MG_MEMORY}" \
    --logFile "${LOGFILE}" \
    --workDir "${TMP_DIR}" \
    ${RESTART_FLAG[@]+"${RESTART_FLAG[@]}"}

echo "==> Pangenome construction completed successfully!"