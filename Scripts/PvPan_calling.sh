#!/usr/bin/env bash
set -euo pipefail

export BAM_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Mapping_benchmarking/personalised/bams"
export GVCF_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Mapping_benchmarking/personalised/gvcf"
export LOG_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Mapping_benchmarking/personalised/logs_gatk"
export REF_FA="/mnt/storage9/amemon/Pvivax_Pangenome/genomes/vivax_simium_cynmolgi/PvP01_MalariaGen.fasta"   # <-- UPDATE THIS PATH

# Add conda env containing gatk if not already active
export GATK_BIN_DIR="/mnt/storage9/amemon/miniconda3/envs/malaria-profiler/bin"
export PATH="${GATK_BIN_DIR}:${PATH}"

# Concurrency & resource tuning (12 jobs × 4 native HMM threads = 48 cores)
export PARALLEL_JOBS=12
export HMM_THREADS=4
export JAVA_MEM_GB=6

mkdir -p "${GVCF_DIR}" "${LOG_DIR}"

for req in "${REF_FA}" "${REF_FA}.fai" "${REF_FA%.*}.dict"; do
    if [[ ! -s "${req}" ]]; then
        echo "ERROR: Missing required reference/index file: ${req}" >&2
        exit 1
    fi
done

run_hc() {
    local bam="$1"
    local sample
    sample=$(basename "${bam}" .sorted.bam)

    local out_gvcf="${GVCF_DIR}/${sample}.g.vcf.gz"
    local out_tbi="${out_gvcf}.tbi"
    local log_file="${LOG_DIR}/${sample}.hc.log"

    # Skip if already completed and indexed
    if [[ -s "${out_gvcf}" && -s "${out_tbi}" ]]; then
        return 0
    fi

    echo "[START HC] ${sample}"
    if gatk --java-options "-Xmx${JAVA_MEM_GB}g -XX:ParallelGCThreads=2" HaplotypeCaller \
        -I "${bam}" \
        -R "${REF_FA}" \
        -O "${out_gvcf}" \
        -ERC GVCF \
        --native-pair-hmm-threads "${HMM_THREADS}" \
        > "${log_file}" 2>&1 && [[ -s "${out_tbi}" ]]; then
        echo "[DONE HC]  ${sample}"
    else
        echo "[FAIL HC]  ${sample} (see ${log_file})" >&2
        rm -f "${out_gvcf}" "${out_tbi}"
        return 1
    fi
}

export -f run_hc

find "${BAM_DIR}" -maxdepth 1 -name "*.sorted.bam" -size +0c | sort \
    | xargs -n 1 -P "${PARALLEL_JOBS}" bash -c 'run_hc "$1"' _ || true

echo "==> Finished! GVCFs in ${GVCF_DIR}:"
echo "    .g.vcf.gz count : $(find "${GVCF_DIR}" -maxdepth 1 -name "*.g.vcf.gz" -size +0c | wc -l)"
echo "    .tbi count      : $(find "${GVCF_DIR}" -maxdepth 1 -name "*.g.vcf.gz.tbi" -size +0c | wc -l)"