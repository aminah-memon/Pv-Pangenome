################################################################################
# ------------------------------------------------------------------------------
# STAGE 1: VCF PREPROCESSING 
# ------------------------------------------------------------------------------
################################################################################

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

PIPELINE_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Variation_analysis/vivax_simium_cynmolgi/"
OUT_DIR="${PIPELINE_DIR}/output_1"

VCF="/mnt/storage9/amemon/Pvivax_Pangenome/Pangenome_construction/vivax_simium_cynmolgi/output_1/PvPan.vcf.gz"
VCF_NORM="${OUT_DIR}/PvPan.norm.vcf.gz"
VCF_SVINFO="${OUT_DIR}/PvPan.norm.svinfo.vcf.gz"

mkdir -p "$PIPELINE_DIR"
mkdir -p "$OUT_DIR"

# ------------------------------------------------------------------------------
# 2. Normalise and annotate structural variants (SVs)
# ------------------------------------------------------------------------------

# Normalise multiallelic sites
bcftools norm -m -any -Oz -o "$VCF_NORM" "$VCF"
tabix "$VCF_NORM"

#ACTIVATE NEW ENV: conda activate truvari_env
# Annotate with SV type and length using truvari svinfo
# This adds SVTYPE and SVLEN INFO fields to sequence-resolved variants
# from vg call which otherwise lack symbolic allele annotations
truvari anno svinfo -o "${VCF_SVINFO}" "${VCF_NORM}"
tabix "${VCF_SVINFO}"

# ------------------------------------------------------------------------------
# 3. Inspect headers and extract variant table
# ------------------------------------------------------------------------------

# Check available INFO and FORMAT fields
bcftools view -h "${VCF_SVINFO}" | grep "##INFO"   | cut -d',' -f1 | cut -d'=' -f3
bcftools view -h "${VCF_SVINFO}" | grep "##FORMAT" | cut -d',' -f1 | cut -d'=' -f3

# Extract variant info + per-sample genotypes to TSV
echo -e "CHROM\tPOS\tREF\tALT\tQUAL\tAC\tAN\tAF\tNS\tSVTYPE\tSVLEN" > "${OUT_DIR}/PvPan.all_variants_info_GT.tsv"

bcftools query \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%AC\t%AN\t%AF\t%NS\t%SVTYPE\t%SVLEN[\t%GT]\n' \
  "${VCF_SVINFO}" >> "${OUT_DIR}/PvPan.all_variants_info_GT.tsv"

# ------------------------------------------------------------------------------
# 4. QC and functional annotation with bcftools csq
# ------------------------------------------------------------------------------

# QUALITY FILTER
# Keep variants present in >1 sample, polymorphic (0 < AF < 1),
# and with absolute allele length <= 10kb
bcftools view \
  -i 'INFO/NS>1 && INFO/AF>0 && INFO/AF<1 && abs(strlen(ALT)-strlen(REF)) <= 10000' \
  "${VCF_SVINFO}" \
  -O z -o "${OUT_DIR}/PvPan.filtered.vcf.gz"
tabix -p vcf "${OUT_DIR}/PvPan.filtered.vcf.gz"

#FUNCTIONAL ANNOTATION WIHT BCFTOOLS CSQ
GFF="/mnt/storage9/amemon/Pvivax_Pangenome/PvP01_v1_MalariaGEN_csq.gff3"

bcftools csq \
  -f /mnt/storage9/amemon/Pvivax_Pangenome/genomes/vivax_simium_cynmolgi/PvP01_MalariaGen.fasta \
  -g "${GFF}" \
  -o "${OUT_DIR}/PvPan.filtered.ann.vcf.gz" -O z \
  "${OUT_DIR}/PvPan.filtered.vcf.gz"

tabix -p vcf "${OUT_DIR}/PvPan.filtered.ann.vcf.gz"

# ------------------------------------------------------------------------------
# 5. Genes of interest
# ------------------------------------------------------------------------------
#Extracts a subset of genes from the annotation using a watchlist, builds extended gene body BED 
#files (with promoter and downstream flanks) and extracts overlapping variants.

WATCHLIST="/mnt/storage9/amemon/Pvivax_Pangenome/Variation_analysis/watchlist.txt"

# Clean carriage returns from watchlist
sed -i 's/\r$//' "${WATCHLIST}"

# Extract GOI features from GFF
grep -F -f "${WATCHLIST}" "${GFF}" > "${OUT_DIR}/GOI.gff3"

# Build BED with 2kb upstream promoter and 500bp downstream flank
awk -v prom=2000 -v down=500 'BEGIN{OFS="\t"} $3=="gene" {
    if (match($9, /ID=([^;]+)/, a)) {
        id = a[1];
        sub(/^gene[:\-]/, "", id);
    } else {
        id = "UNKNOWN";
    }

    if ($7=="+") {
        start = $4 - prom;
        if (start < 0) start = 0;
        end = $5 + down;
    } else {
        start = $4 - down;
        if (start < 0) start = 0;
        end = $5 + prom;
    }

    bed_start = (start - 1 < 0) ? 0 : start - 1;

    print $1, bed_start, end, id, ".", $7;
}' "${OUT_DIR}/GOI.gff3" > "${OUT_DIR}/genes_of_interest.bed"

# Extract GOI variants from the ANNOTATED VCF
bcftools view -R "${OUT_DIR}/genes_of_interest.bed" \
  -Oz -o "${OUT_DIR}/PvPan.filtered.ann.GOI.vcf.gz" \
  "${OUT_DIR}/PvPan.filtered.ann.vcf.gz"

bcftools index -f -t "${OUT_DIR}/PvPan.filtered.ann.GOI.vcf.gz"

# ------------------------------------------------------------------------------
# 5. EXPORT ANNOTATED TABLES
# ------------------------------------------------------------------------------
bcftools query \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%AC\t%AN\t%AF\t%NS\t%SVTYPE\t%SVLEN\t%BCSQ[\t%GT]\n' \
  "${OUT_DIR}/PvPan.filtered.ann.vcf.gz" > "${OUT_DIR}/annotated_table.tsv"

bcftools query \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%AC\t%AN\t%AF\t%NS\t%SVTYPE\t%SVLEN\t%BCSQ[\t%GT]\n' \
  "${OUT_DIR}/PvPan.filtered.ann.GOI.vcf.gz" > "${OUT_DIR}/GOI_table.tsv"

bcftools query -l "${OUT_DIR}/PvPan.filtered.ann.GOI.vcf.gz" > "${OUT_DIR}/haplos.txt"

# ------------------------------------------------------------------------------
# 6. Graph Region Extraction and Visualisation
# ------------------------------------------------------------------------------
#Regions of interest are extracted from the pangenome graph for visualisation in 
#the sequence tube map (https://github.com/vgteam/sequenceTubeMap) and as ODGI images. 

GRAPH_FILE="/mnt/storage9/amemon/Pvivax_Pangenome/Pangenome_construction/vivax_simium_cynmolgi/output_1/PvPan.full.og"
OUT_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Variation_analysis/vivax_simium_cynmolgi/output_1"
mkdir -p "${OUT_DIR}/subgraphs"

# PVP01_1010900 (MDR1, minus strand: 478739-483133) 
REGION="PvP01_MalariaGen#0#PvP01_10_v1:478239-485133"
NAME="PVP01_1010900_MDR1"

# 1. Extract subgraph from full ODGI graph
odgi extract \
  -i "${GRAPH_FILE}" \
  -r "${REGION}" \
  -o "${OUT_DIR}/subgraphs/${NAME}.og"

odgi viz \
  -i "${OUT_DIR}/subgraphs/${NAME}.og" \
  -o "${OUT_DIR}/subgraphs/${NAME}.png" 

odgi view \
  -i "${OUT_DIR}/subgraphs/${NAME}.sorted.og" \
  -g > "${OUT_DIR}/subgraphs/${NAME}.gfa"


################################################################################
# ------------------------------------------------------------------------------
# STAGE 2: Statistical Analysis and Plotting
# ------------------------------------------------------------------------------
################################################################################

