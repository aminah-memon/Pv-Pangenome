#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Pipeline: Parallel Graph-to-BAM Surjection (vg surject + samtools)
# ==============================================================================
# Description:
#   Projects personalized pangenome alignments (.gaf.gz) onto linear reference
#   coordinates:
#     1. Extracts target reference paths (-F) from the pangenome graph.
#     2. Runs vg surject against each sample's personalized .gbz and .gaf.gz.
#     3. Strips the PanSN prefix (e.g., PvP01#0#) via samtools reheader so
#        contig names match the linear reference FASTA for GATK/DeepVariant/DELLY.
#     4. Coordinate-sorts and indexes the final BAM (.bam + .bam.bai).
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. User Configuration & Paths (Update REF_SAMPLE & STRIP_PREFIX if needed)
# ------------------------------------------------------------------------------
export REF_SAMPLE="PvP01_MalariaGen"
export STRIP_PREFIX="PvP01_MalariaGen#0#"

export CACTUS_VENV="/mnt/storage9/amemon/cactus-bin-v2.9.3/venv-cactus-v2.9.3/bin/activate"
export CONDA_BIN_DIR="/mnt/storage9/amemon/miniconda3/envs/malaria-profiler/bin"

export PAN_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Pangenome_construction/vivax_simium_cynmolgi/output"
export PAN_PREFIX="PvPan"
export OUT_BASE="/mnt/storage9/amemon/Pvivax_Pangenome/Mapping_benchmarking"

export PATHS_FILE="${OUT_BASE}/BAM/${REF_SAMPLE}.paths.txt"

# Compute settings (6 × 8 = 48 cores)
export PARALLEL_SAMPLES=6
export THREADS_PER_SAMPLE=8
export SORT_MEM_PER_THREAD="2G"

# ------------------------------------------------------------------------------
# 2. Environment Activation & Pre-flight Validation
# ------------------------------------------------------------------------------
echo "==> Activating environment..."
export PYTHONPATH="${PYTHONPATH:-}"
set +u
# shellcheck source=/dev/null
source "${CACTUS_VENV}"
set -u
export PATH="${CONDA_BIN_DIR}:${PATH}"

for cmd in vg samtools; do
    if ! command -v "${cmd}" >/dev/null 2>&1; then
        echo "ERROR: Required command '${cmd}' not found in PATH." >&2
        exit 1
    fi
done

mkdir -p "${OUT_BASE}"/{BAM/logs,tmp_surject}

# ------------------------------------------------------------------------------
# 3. Generate Reference Path List (-F)
# ------------------------------------------------------------------------------
PATH_SOURCE_GBZ="${PAN_DIR}/${PAN_PREFIX}.gbz"
[ -s "${PATH_SOURCE_GBZ}" ] || PATH_SOURCE_GBZ="${PAN_DIR}/${PAN_PREFIX}.gbz"

echo "==> Extracting ${REF_SAMPLE} paths from ${PATH_SOURCE_GBZ}..."
vg paths -x "${PATH_SOURCE_GBZ}" -S "${REF_SAMPLE}" -L > "${PATHS_FILE}"

if [ ! -s "${PATHS_FILE}" ]; then
    echo "ERROR: No paths matched REF_SAMPLE='${REF_SAMPLE}' in ${PATH_SOURCE_GBZ}." >&2
    echo "Run 'vg paths -x ${PATH_SOURCE_GBZ} -L | head' to verify exact prefix." >&2
    exit 1
fi
echo "==> Saved $(wc -l < "${PATHS_FILE}") reference paths to ${PATHS_FILE}"

# ------------------------------------------------------------------------------
# 4. Per-Sample Surjection Worker Function
# ------------------------------------------------------------------------------
surject_sample() {
    local sample="$1"

    local sample_gbz="${OUT_BASE}/gbz/${PAN_PREFIX}.${sample}.personalized.gbz"
    local sample_gaf="${OUT_BASE}/gaf/${PAN_PREFIX}.${sample}.personalized.gaf.gz"
    local out_bam="${OUT_BASE}/BAM/${sample}.sorted.bam"
    local sample_tmp="${OUT_BASE}/tmp_surject/${sample}"
    local log_file="${OUT_BASE}/BAM/logs/${sample}.log"
    local done_file="${OUT_BASE}/BAM/logs/${sample}.done"

    if [ -f "${done_file}" ]; then
        return 0
    fi

    if [ ! -s "${sample_gbz}" ] || [ ! -s "${sample_gaf}" ]; then
        echo "[SKIP MISSING INPUT] ${sample}" >&2
        return 1
    fi

    echo "[START] ${sample}"
    mkdir -p "${sample_tmp}"

    # Surject GAF -> BAM, strip PanSN contig prefix, and coordinate-sort
    vg surject \
        -x "${PAN_DIR}/${PAN_PREFIX}.gbz" \
        -G "${sample_gaf}" \
        --interleaved \
        -F "${PATHS_FILE}" \
        -b \
        -t "${THREADS_PER_SAMPLE}" \
        -N "${sample}" \
        -R "ID:1 LB:lib1 SM:${sample} PL:illumina PU:unit1" \
        2> "${log_file}" \
    | samtools reheader -c "sed 's/${STRIP_PREFIX}//g'" - \
        2>> "${log_file}" \
    | samtools sort \
        -@ "${THREADS_PER_SAMPLE}" \
        -m "${SORT_MEM_PER_THREAD}" \
        -T "${sample_tmp}/${sample}" \
        -o "${out_bam}" \
        - >> "${log_file}" 2>&1

    # Verify all three stages in the pipe succeeded
    local ps=("${PIPESTATUS[@]}")
    if [ "${ps[0]}" -eq 0 ] && [ "${ps[1]}" -eq 0 ] && [ "${ps[2]}" -eq 0 ] && [ -s "${out_bam}" ]; then
        samtools index -@ "${THREADS_PER_SAMPLE}" "${out_bam}" >> "${log_file}" 2>&1
        rm -rf "${sample_tmp}"
        touch "${done_file}"
        echo "[DONE]  ${sample}"
    else
        echo "[FAIL]  ${sample} (see ${log_file})" >&2
        rm -f "${out_bam}" "${out_bam}.bai"
        rm -rf "${sample_tmp}"
        return 1
    fi
}

export -f surject_sample

# ------------------------------------------------------------------------------
# 5. Execute Across All Mapped Samples
# ------------------------------------------------------------------------------
mapfile -t SAMPLES < <(
    for f in "${OUT_BASE}/gaf/${PAN_PREFIX}."*.personalized.gaf.gz; do
        [ -e "$f" ] || continue
        fname=$(basename "$f")
        fname="${fname#"${PAN_PREFIX}".}"
        echo "${fname%.personalized.gaf.gz}"
    done | sort
)

echo "==> Found ${#SAMPLES[@]} mapped samples. Running ${PARALLEL_SAMPLES} in parallel..."

printf "%s\n" "${SAMPLES[@]}" \
    | xargs -I {} -P "${PARALLEL_SAMPLES}" bash -c 'surject_sample "$@"' _ {}

echo "==> Surjection complete! Sorted & indexed BAMs are in ${OUT_BASE}/BAM/"
