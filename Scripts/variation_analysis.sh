#04/10/2026
    #done for vivax_simium_cynmolgi genomes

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

PIPELINE_DIR="/mnt/storage9/amemon/Pvivax_Pangenome/Variation_analysis/vivax_simium_cynmolgi"
OUT_DIR="${PIPELINE_DIR}/output"

VCF="/mnt/storage9/amemon/Pvivax_Pangenome/Pangenome_construction/vivax_simium_cynmolgi/output/PvPan.vcf.gz"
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

# Keep variants present in >1 sample, polymorphic (0 < AF < 1),
# and with absolute allele length <= 10kb
bcftools view \
  -i 'INFO/NS>1 && INFO/AF>0 && INFO/AF<1 && abs(strlen(ALT)-strlen(REF)) <= 10000' \
  "${VCF_SVINFO}" \
  -O z -o "${OUT_DIR}/PvPan.filtered.vcf.gz"
tabix -p vcf "${OUT_DIR}/PvPan.filtered.vcf.gz"

bcftools csq \
  -f /mnt/storage9/amemon/Pvivax_Pangenome/genomes/vivax/vivax_PvP01.fasta \
  -g "/mnt/storage9/amemon/vivax/reference/PlasmoDB-68_PvivaxP01.csq_ready.gff" \
  -o "${OUT_DIR}/PvPan.filtered.ann.vcf.gz" -O z \
  "${OUT_DIR}/PvPan.filtered.vcf.gz"