#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# Pipeline: Personalized Pangenome Read Mapping (KMC + vg haplotypes + vg giraffe)
# ==============================================================================
# Description:
#   Maps trimmed, host-depleted paired-end Illumina reads to a personalized
#   pangenome graph, resolving inputs from batch_0-100_samples.tsv:
#     - Multi-run samples  -> ${MERGED_DIR}/<SAMPLE>_merged_{1,2}.fastq.gz
#     - Single-run samples -> ${FASTQ_DIR}/<ENA_ID>_{1,2}.trimmed.clean_{1,2}.fastq.gz
#
#   Steps per <SAMPLE>:
#     1. Counts k=29 k-mers from sample FASTQs using native KMC (.kff).
#     2. Generates a sample-specific personalized .gbz graph using vg haplotypes.
#     3. Aligns paired-end reads against the personalized .gbz using vg giraffe
#        and compresses alignments to .gaf.gz.
#     4. Surjects to BAM and verifies final BAM/BAI outputs per sample.
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. User Configuration & Paths
# ------------------------------------------------------------------------------
export CACTUS_VENV="/mnt/storage9/amemon/cactus-bin-v2.9.3/venv-cactus-v2.9.3/bin/activate"
export KMC_BIN_DIR="/mnt/storage9/amemon/miniconda3/envs/malaria-profiler/bin"

export SAMPLES_TSV="/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/data_info/batches/batch_0-100_samples.tsv"
export FASTQ_DIR="/mnt/storage9/amemon/vivax/Pv4_MalariaGen_Dataset/fastq/batch_0-100"
export MERGED_DIR="${FASTQ_DIR}/merged"

export R1_SUFFIX="_1.trimmed.clean_1.fastq.gz"
export R2_SUFFIX="_2.trimmed.clean_2.fastq.gz"
export MERGED_R1_SUFFIX="_merged_1.fastq.gz"
export MERGED_R2_SUFFIX="_merged_2.fastq.gz"

export PAN_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Pangenome_construction/vivax_simium_cynmolgi/output"
export PAN_PREFIX="PvPan"

export OUT_BASE="/mnt/storage9/amemon/Pvivax_Pangenome/Mapping_benchmarking/personalised"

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

for req_file in "${SAMPLES_TSV}" "${PAN_DIR}/${PAN_PREFIX}.gbz" "${PAN_DIR}/${PAN_PREFIX}.hapl"; do
    if [ ! -s "${req_file}" ]; then
        echo "ERROR: Required file missing or empty: ${req_file}" >&2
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
    local r1="$2"
    local r2="$3"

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
        echo "[SKIP MISSING FASTQ] ${sample} (${r1} | ${r2})" >&2
        return 1
    fi

    echo "[START] ${sample}"

    mkdir -p "${sample_tmp}"
    printf "%s\n%s\n" "${r1}" "${r2}" > "${reads_list}"

    # Step A: Extract k=29 k-mers into KFF format using native KMC
    if ! kmc \
        -k"${KMER_SIZE}" \
        -m"${KMC_MEM_GB}" \
        -okff \
        -t"${THREADS_PER_SAMPLE}" \
        @"${reads_list}" \
        "${kff_prefix}" \
        "${sample_tmp}" > "${log_file}" 2>&1 || [ ! -s "${kff_prefix}.kff" ]; then
        echo "[FAIL KMC] ${sample} (see ${log_file})" >&2
        rm -rf "${sample_tmp}"
        return 1
    fi

    # Step B: Sample sample-specific haplotypes into a personalized .gbz graph
    if ! vg haplotypes \
        -v 2 \
        -t "${THREADS_PER_SAMPLE}" \
        -i "${PAN_DIR}/${PAN_PREFIX}.hapl" \
        -k "${kff_prefix}.kff" \
        -g "${out_gbz}" \
        "${PAN_DIR}/${PAN_PREFIX}.gbz" >> "${log_file}" 2>&1 || [ ! -s "${out_gbz}" ]; then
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
# 5. Resolve Sample FASTQ Paths from TSV & Execute Pipeline
# ------------------------------------------------------------------------------
echo "==> Resolving sample FASTQ paths from ${SAMPLES_TSV}..."

job_args=()
single_count=0
merged_count=0

while IFS=$'\t' read -r sample runs_str || [[ -n "${sample}" ]]; do
    sample="${sample%$'\r'}"
    runs_str="${runs_str%$'\r'}"
    [[ -z "${sample}" || "${sample}" == "sample" || "${sample}" == \#* ]] && continue

    IFS=',' read -ra runs <<< "${runs_str}"

    if (( ${#runs[@]} > 1 )); then
        r1="${MERGED_DIR}/${sample}${MERGED_R1_SUFFIX}"
        r2="${MERGED_DIR}/${sample}${MERGED_R2_SUFFIX}"
        ((merged_count++))
    else
        single_run="$(echo "${runs[0]}" | xargs)"
        r1="${FASTQ_DIR}/${single_run}${R1_SUFFIX}"
        r2="${FASTQ_DIR}/${single_run}${R2_SUFFIX}"
        ((single_count++))
    fi

    job_args+=("${sample}" "${r1}" "${r2}")
done < "${SAMPLES_TSV}"

total_samples=$((single_count + merged_count))
echo "==> Found ${total_samples} samples (${single_count} single-run, ${merged_count} merged). Running ${PARALLEL_SAMPLES} in parallel..."

printf "%s\0" "${job_args[@]}" \
    | xargs -0 -n 3 -P "${PARALLEL_SAMPLES}" bash -c 'process_sample "$@"' _

echo "==> Pipeline finished! Personalized GBZs in ${OUT_BASE}/gbz and GAFs in ${OUT_BASE}/gaf"

# ------------------------------------------------------------------------------
# 6. Surject to BAM
# ------------------------------------------------------------------------------
bash /mnt/storage9/amemon/Pvivax_Pangenome/Scripts/PvPan_surject.sh

# ------------------------------------------------------------------------------
# 7. Check all BAMs are present (verified against sample names in SAMPLES_TSV)
# ------------------------------------------------------------------------------
BAM_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Mapping_benchmarking/personalised/bams"

total=0
ok=0
missing_bam=()
missing_bai=()

while IFS=$'\t' read -r sample _; do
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
done < "${SAMPLES_TSV}"

echo "=========================================="
echo "Total samples in TSV  : ${total}"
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