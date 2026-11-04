#conda activate quast_env

#!/bin/bash
set -eo pipefail

# Directory paths
GENOMES_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/genomes/all"
BASE_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/QC_script"
OUT_TSV="${BASE_DIR}/pangenome_assembly_qc_summary.tsv"
THREADS=16
LINEAGE="plasmodium_odb10"

mkdir -p "$BASE_DIR"

# 1. Initialize TSV Header (only if file does not exist)
if [ ! -f "$OUT_TSV" ]; then
    printf "Species\tAssembly\tTotal_Length_bp\tContigs\tN50_bp\tL50\tGC_Perc\tN_per_100kb\tBUSCO_Complete_Perc\tBUSCO_Single_Perc\tBUSCO_Duplicated_Perc\tBUSCO_Fragmented_Perc\tBUSCO_Missing_Perc\n" > "$OUT_TSV"
fi

# 2. Loop through all FASTA files directly in the genomes folder
find "$GENOMES_DIR" -maxdepth 1 -type f \( -name "*.fasta" -o -name "*.fna" -o -name "*.fa" -o -name "*.fasta.gz" -o -name "*.fna.gz" \) | sort | while read -r FNA_PATH; do
    FILENAME=$(basename "$FNA_PATH")
    ASM_NAME=$(echo "$FILENAME" | sed -E 's/\.(fasta|fna|fa)(\.gz)?$//')

    # Parse Species and Strain/Accession if separated by underscore
    if [[ "$ASM_NAME" =~ ^(Plasmodium_[a-zA-Z0-9]+)_(.+)$ ]]; then
        SPECIES="${BASH_REMATCH[1]}"
        ASM_ID="${BASH_REMATCH[2]}"
    elif [[ "$ASM_NAME" =~ ^([a-zA-Z]+)_(.+)$ ]]; then
        SPECIES="Plasmodium_${BASH_REMATCH[1]}"
        ASM_ID="${BASH_REMATCH[2]}"
    else
        SPECIES="Plasmodium"
        ASM_ID="$ASM_NAME"
    fi

    echo "=========================================================="
    echo "Processing [${SPECIES}] : ${ASM_ID}"
    echo "File: ${FNA_PATH}"
    echo "=========================================================="

    SAMPLE_QC_DIR="${BASE_DIR}/${ASM_NAME}"
    QUAST_OUT="${SAMPLE_QC_DIR}/quast_out"
    BUSCO_OUT="${SAMPLE_QC_DIR}/busco_out"
    mkdir -p "$SAMPLE_QC_DIR"

    # --- Run QUAST ---
    if [ ! -f "${QUAST_OUT}/report.tsv" ]; then
        echo "Running QUAST..."
        quast "$FNA_PATH" -o "$QUAST_OUT" -t "$THREADS" --silent
    else
        echo "QUAST output already exists, skipping run..."
    fi

    # --- Run BUSCO ---
    EXISTING_BUSCO=$(find "$SAMPLE_QC_DIR" -maxdepth 3 -name "short_summary.*" 2>/dev/null | head -n 1 || true)
    if [ -z "$EXISTING_BUSCO" ]; then
        echo "Running BUSCO..."
        busco -i "$FNA_PATH" -o "busco_out" --out_path "$SAMPLE_QC_DIR" \
              -l "$LINEAGE" -m genome --cpu "$THREADS" --quiet -f
    else
        echo "BUSCO output already exists, skipping run..."
    fi

    # --- Parse QUAST Metrics ---
    QUAST_REPORT="${QUAST_OUT}/report.tsv"
    if [ -f "$QUAST_REPORT" ]; then
        TOTAL_LEN=$(awk -F'\t' '$1=="Total length" {print $2}' "$QUAST_REPORT")
        CONTIGS=$(awk -F'\t' '$1=="# contigs" {print $2}' "$QUAST_REPORT")
        N50=$(awk -F'\t' '$1=="N50" {print $2}' "$QUAST_REPORT")
        L50=$(awk -F'\t' '$1=="L50" {print $2}' "$QUAST_REPORT")
        GC=$(awk -F'\t' '$1=="GC (%)" {print $2}' "$QUAST_REPORT")
        N_RATE=$(awk -F'\t' '$1=="# N'\''s per 100 kbp" {print $2}' "$QUAST_REPORT")
    else
        TOTAL_LEN="NA"; CONTIGS="NA"; N50="NA"; L50="NA"; GC="NA"; N_RATE="NA"
    fi

    # --- Parse BUSCO Metrics ---
    BUSCO_JSON=$(find "$SAMPLE_QC_DIR" -maxdepth 3 -name "short_summary.*.json" 2>/dev/null | head -n 1 || true)
    if [ -n "$BUSCO_JSON" ] && [ -f "$BUSCO_JSON" ]; then
        BUSCO_VALS=$(python3 - "$BUSCO_JSON" << 'PYEOF'
import json, sys
try:
    with open(sys.argv[1]) as f:
        r = json.load(f)["results"]
    c = r.get("Complete percentage", "NA")
    s = r.get("Single copy percentage", "NA")
    d = r.get("Multi copy percentage", "NA")
    fr = r.get("Fragmented percentage", "NA")
    m = r.get("Missing percentage", "NA")
    print(f"{c}\t{s}\t{d}\t{fr}\t{m}")
except Exception:
    print("NA\tNA\tNA\tNA\tNA")
PYEOF
)
        IFS=$'\t' read -r C_PERC S_PERC D_PERC F_PERC M_PERC <<< "$BUSCO_VALS"
    else
        C_PERC="NA"; S_PERC="NA"; D_PERC="NA"; F_PERC="NA"; M_PERC="NA"
    fi

    # --- Append to Master TSV ---
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "$SPECIES" "$ASM_ID" "$TOTAL_LEN" "$CONTIGS" "$N50" "$L50" "$GC" "$N_RATE" \
      "$C_PERC" "$S_PERC" "$D_PERC" "$F_PERC" "$M_PERC" >> "$OUT_TSV"

    echo "Recorded metrics for ${ASM_ID}."
done

echo "=========================================================="
echo "QC pipeline complete! Summary saved to: ${OUT_TSV}"
echo "=========================================================="