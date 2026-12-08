#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Pipeline: Personalized Pangenome Read Mapping (KMC + vg haplotypes + vg giraffe)
# ==============================================================================
# Description:
#   Maps trimmed, host-depleted paired-end Illumina reads to a personalized
#   pangenome graph:
#     1. Counts k=29 k-mers from sample FASTQs using native KMC (.kff).
#     2. Generates a sample-specific personalized .gbz graph using vg haplotypes.
#     3. Aligns paired-end reads against the personalized .gbz using vg giraffe
#        and compresses alignments to .gaf.gz.
#     4. Surject to BAM
#
# Inputs:
#   - Paired-end FASTQs : /mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/fastq/batch_0-100/<ACCESSION>_{1,2}.trimmed.clean_{1,2}.fastq.gz
#   - Pangenome files   : /mnt/storage9/amemon/Pvivax_Pangenome/Pangenome_construction/vivax_simium_cynmolgi/output/PvPan.{gbz,hapl}
#
# Outputs (under /mnt/storage9/amemon/Pvivax_Pangenome/Mapping_benchmarking):
#   - gbz/PvPan.<ACCESSION>.personalized.gbz    : Sample-specific personalized graph
#   - gaf/PvPan.<ACCESSION>.personalized.gaf.gz : Bgzipped graph alignments (GAF)
#   - kmc/<ACCESSION>.kff                       : Sample k=29 k-mer count index
#   - logs/<ACCESSION>.log                      : Combined KMC, vg haplotypes & giraffe logs
#   - logs/<ACCESSION>.done                     : Checkpoint marker for completed runs
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. User Configuration & Paths
# ------------------------------------------------------------------------------
export CACTUS_VENV="/mnt/storage9/amemon/cactus-bin-v2.9.3/venv-cactus-v2.9.3/bin/activate"
export KMC_BIN_DIR="/mnt/storage9/amemon/miniconda3/envs/malaria-profiler/bin"

export FASTQ_DIR="/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/fastq/batch_0-100"
export R1_SUFFIX="_1.trimmed.clean_1.fastq.gz"
export R2_SUFFIX="_2.trimmed.clean_2.fastq.gz"

export PAN_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Pangenome_construction/vivax_simium_cynmolgi/output"
export PAN_PREFIX="PvPan"

export OUT_BASE="/mnt/storage9/amemon/Pvivax_Pangenome/Mapping_benchmarking"

# Compute & KMC parameters
export PARALLEL_SAMPLES=6     # 6 samples concurrently
export THREADS_PER_SAMPLE=8   # 6 × 8 = 48 cores (50% of 96 cores)
export KMER_SIZE=29           # Required by vg haplotypes / giraffe
export KMC_MEM_GB=12          # 6 × 12 = 72 GiB max RAM

# ------------------------------------------------------------------------------
# 2. Environment Activation & Pre-flight Validation
# ------------------------------------------------------------------------------
echo "==> Activating Cactus v2.9.3 environment and adding KMC to PATH..."
export PYTHONPATH="${PYTHONPATH:-}"
set +u
# shellcheck source=/dev/null
source "${CACTUS_VENV}"
set -u

export PATH="${KMC_BIN_DIR}:${PATH}"

for cmd in kmc vg bgzip; do
    if ! command -v "${cmd}" >/dev/null 2>&1; then
        echo "ERROR: Required command '${cmd}' not found in PATH." >&2
        exit 1
    fi
done

for req_file in "${PAN_DIR}/${PAN_PREFIX}.gbz" "${PAN_DIR}/${PAN_PREFIX}.hapl"; do
    if [ ! -s "${req_file}" ]; then
        echo "ERROR: Required pangenome file missing or empty: ${req_file}" >&2
        exit 1
    fi
done

# ------------------------------------------------------------------------------
# 3. Directory Setup
# ------------------------------------------------------------------------------
mkdir -p "${OUT_BASE}"/{kmc,gbz,gaf,logs,tmp}

# ------------------------------------------------------------------------------
# 4. Per-Sample Worker Function (KMC + vg haplotypes + vg giraffe)
# ------------------------------------------------------------------------------
process_sample() {
    local sample="$1"

    local r1="${FASTQ_DIR}/${sample}${R1_SUFFIX}"
    local r2="${FASTQ_DIR}/${sample}${R2_SUFFIX}"
    local sample_tmp="${OUT_BASE}/tmp/${sample}"
    local reads_list="${sample_tmp}/${sample}.reads.txt"
    local kff_prefix="${OUT_BASE}/kmc/${sample}"
    local out_gbz="${OUT_BASE}/gbz/${PAN_PREFIX}.${sample}.personalized.gbz"
    local out_gaf="${OUT_BASE}/gaf/${PAN_PREFIX}.${sample}.personalized.gaf.gz"
    local log_file="${OUT_BASE}/logs/${sample}.log"
    local done_file="${OUT_BASE}/logs/${sample}.done"

    if [ -f "${done_file}" ]; then
        return 0
    fi

    if [ ! -s "${r1}" ] || [ ! -s "${r2}" ]; then
        echo "[SKIP MISSING FASTQ] ${sample}" >&2
        return 1
    fi

    echo "[START] ${sample}"

    mkdir -p "${sample_tmp}"
    printf "%s\n%s\n" "${r1}" "${r2}" > "${reads_list}"

    # Step A: Extract k=29 k-mers into KFF format using native KMC
    kmc \
        -k"${KMER_SIZE}" \
        -m"${KMC_MEM_GB}" \
        -okff \
        -t"${THREADS_PER_SAMPLE}" \
        @"${reads_list}" \
        "${kff_prefix}" \
        "${sample_tmp}" > "${log_file}" 2>&1

    if [ $? -ne 0 ] || [ ! -s "${kff_prefix}.kff" ]; then
        echo "[FAIL KMC] ${sample} (see ${log_file})" >&2
        rm -rf "${sample_tmp}"
        return 1
    fi

    # Step B: Sample sample-specific haplotypes into a personalized .gbz graph
    vg haplotypes \
        -v 2 \
        -t "${THREADS_PER_SAMPLE}" \
        -i "${PAN_DIR}/${PAN_PREFIX}.hapl" \
        -k "${kff_prefix}.kff" \
        -g "${out_gbz}" \
        "${PAN_DIR}/${PAN_PREFIX}.gbz" >> "${log_file}" 2>&1

    if [ $? -ne 0 ] || [ ! -s "${out_gbz}" ]; then
        echo "[FAIL HAPLOTYPES] ${sample} (see ${log_file})" >&2
        rm -f "${out_gbz}"
        rm -rf "${sample_tmp}"
        return 1
    fi

    # Step C: Align paired-end reads to the personalized .gbz graph
    vg giraffe \
        -Z "${out_gbz}" \
        -f "${r1}" \
        -f "${r2}" \
        -o gaf \
        --sample "${sample}" \
        --threads "${THREADS_PER_SAMPLE}" \
        --progress \
        2>> "${log_file}" | bgzip > "${out_gaf}"

    if [ "${PIPESTATUS[0]}" -eq 0 ] && [ -s "${out_gbz}" ] && [ -s "${out_gaf}" ]; then
        rm -rf "${sample_tmp}"
        touch "${done_file}"
        echo "[DONE]  ${sample}"
    else
        echo "[FAIL GIRAFFE] ${sample} (see ${log_file})" >&2
        rm -f "${out_gbz}" "${out_gaf}"
        rm -rf "${sample_tmp}"
        return 1
    fi
}

export -f process_sample

# ------------------------------------------------------------------------------
# 5. Execute Pipeline Across All Paired-End Samples
# ------------------------------------------------------------------------------
echo "==> Discovering samples in ${FASTQ_DIR}..."

mapfile -t SAMPLES < <(
    for f in "${FASTQ_DIR}"/*"${R1_SUFFIX}"; do
        [ -e "$f" ] || continue
        fname=$(basename "$f")
        echo "${fname%"$R1_SUFFIX"}"
    done | sort
)

echo "==> Found ${#SAMPLES[@]} paired-end samples. Running ${PARALLEL_SAMPLES} in parallel..."

printf "%s\n" "${SAMPLES[@]}" \
    | xargs -I {} -P "${PARALLEL_SAMPLES}" bash -c 'process_sample "$@"' _ {}

echo "==> Pipeline finished! Personalized GBZs in ${OUT_BASE}/gbz and GAFs in ${OUT_BASE}/gaf"

# ------------------------------------------------------------------------------
# 6. Surject to BAM
# ------------------------------------------------------------------------------

bash /mnt/storage9/amemon/Pvivax_Pangenome/Scripts/PvPan_surject.sh

# ------------------------------------------------------------------------------
# 7. Check all bams are there
# ------------------------------------------------------------------------------

BAM_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Mapping_benchmarking/BAM"
SAMPLE_LIST="/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/data_info/batches/batch_0-100_ena.txt"

total=0
ok=0
missing_bam=()
missing_bai=()

# Reads column 1 (handles plain 1-column lists or TSVs, strips \r, skips blank/header lines)
while IFS=$'\t ' read -r sample _; do
    sample="${sample//$'\r'/}"
    [[ -z "${sample}" || "${sample}" == "run_accession" || "${sample}" == "sample" || "${sample}" == \#* ]] && continue

    ((total++))
    bam="${BAM_DIR}/${sample}.sorted.bam"
    bai="${BAM_DIR}/${sample}.sorted.bam.bai"

    has_bam=true
    has_bai=true

    if [[ ! -s "${bam}" ]]; then
        missing_bam+=("${sample}")
        has_bam=false
    fi

    if [[ ! -s "${bai}" ]]; then
        missing_bai+=("${sample}")
        has_bai=false
    fi

    if ${has_bam} && ${has_bai}; then
        ((ok++))
    fi
done < "${SAMPLE_LIST}"

echo "=========================================="
echo "Total samples in list : ${total}"
echo "Complete (BAM + BAI)  : ${ok}"
echo "Missing/empty BAM     : ${#missing_bam[@]}"
echo "Missing/empty BAI     : ${#missing_bai[@]}"
echo "=========================================="

if (( ${#missing_bam[@]} > 0 )); then
    echo "Samples missing .sorted.bam:"
    printf "  %s\n" "${missing_bam[@]}"
fi

if (( ${#missing_bai[@]} > 0 )); then
    echo "Samples missing .sorted.bam.bai:"
    printf "  %s\n" "${missing_bai[@]}"
fi

# ------------------------------------------------------------------------------
# 8. Check bamstats
# ------------------------------------------------------------------------------

bash /mnt/storage9/amemon/Pvivax_Pangenome/Scripts/PvPan_bam_qc.sh