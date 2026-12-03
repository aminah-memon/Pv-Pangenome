library(dplyr)
library(ggplot2)
library(GenomicRanges)
library(tidyr)
library(stringr)
library(readr)
library(purrr)
library(scales)

############################################################
# CONFIGURATION
############################################################

VARIANTS_FILE <- "/mnt/storage9/amemon/Pvivax_Pangenome/Variation_analysis/vivax_simium_cynmolgi/output_1/PvPan.all_variants_info_GT.tsv"
SAMPLES_FILE  <- "/mnt/storage9/amemon/Pvivax_Pangenome/genomes/vivax_simium_cynmolgi/samples.txt"
GFF_FILE      <- "/mnt/storage9/amemon/Pvivax_Pangenome/PvP01_v1_MalariaGEN.gff3"
GOI_BED       <- "/mnt/storage9/amemon/Pvivax_Pangenome/Variation_analysis/vivax_simium_cynmolgi/output_1/genes_of_interest.bed"
LDH_BED       <- "/mnt/storage9/amemon/Pvivax_Pangenome/bedfiles/LDH.bed"
BED_DIR       <- "/mnt/storage9/amemon/Pvivax_Pangenome/bedfiles"
FAI_FILE <- "/mnt/storage9/amemon/Pvivax_Pangenome/genomes/vivax_simium_cynmolgi/PvP01_MalariaGen.fasta.fai"

pals <- c("#2BAE84","#3366CC","#8153A6","#E87DBF","#FF7033",
          "#F4A736","#D6A419","#3FB1C2","#8ACB4A","#A5426D","#6EC4E8")

OUT_DIR <- "/mnt/storage9/amemon/Pvivax_Pangenome/Variation_analysis/vivax_simium_cynmolgi/output_2"

# Subdirectories for all pipeline stages
DIR_SUMMARIES <- file.path(OUT_DIR, "summary_tables")
DIR_PLOTS     <- file.path(OUT_DIR, "core_plots")
DIR_GOI       <- file.path(OUT_DIR, "goi_analysis")
DIR_LDH       <- file.path(OUT_DIR, "ldh_analysis")
DIR_COMPLEX   <- file.path(OUT_DIR, "complex_loci")
DIR_REGIONS   <- file.path(OUT_DIR, "regional_analysis")
DIR_DENSITY   <- file.path(OUT_DIR, "chromosomal_sv_density")
DIR_ENRICH    <- file.path(OUT_DIR, "sv_enrichment")

for (d in c(OUT_DIR, DIR_SUMMARIES, DIR_PLOTS, DIR_GOI, DIR_LDH,
            DIR_COMPLEX, DIR_REGIONS, DIR_DENSITY, DIR_ENRICH)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

############################################################
# 1. LOAD DATA
############################################################

samples <- read.delim(SAMPLES_FILE, header = FALSE, stringsAsFactors = FALSE)

# Exclude reference genome PvP01_MalariaGen (which is not a genotype column in the VCF)
sample_cols <- samples$V1[samples$V1 != "PvP01_MalariaGen"]

# Re-read skipping the header row (row 1) so numeric columns aren't coerced to character
variants <- read.delim(
  VARIANTS_FILE,
  header = FALSE,
  skip = 1,
  na.strings = c(".", "NA", ""),
  stringsAsFactors = FALSE
)

colnames(variants) <- c("CHR", "POS", "REF", "ALT", "QUAL",
                        "AC", "AN", "AF", "NS",
                        "SVTYPE", "SVLEN",
                        sample_cols)

variants$SVLEN <- as.numeric(variants$SVLEN)

dim(variants)
head(variants, 3)

############################################################
# 2. VARIANT PROCESSING AND CLASSIFICATION
############################################################

process_variants <- function(df,
                             sample_cols,
                             missing_threshold = 0.9,
                             filter_NS         = FALSE,
                             remove_fixed      = FALSE,
                             max_len           = 10000) {

  df <- df %>%
    mutate(
      LEN          = nchar(ALT) - nchar(REF),
      ABSLEN       = abs(LEN),
      n_missing    = rowSums(across(all_of(sample_cols),
                                    ~ . %in% c(".", NA))),
      missing_frac = n_missing / length(sample_cols)
    )

  df <- df %>%
    filter(missing_frac <= missing_threshold) %>%
    filter(AF != 0)

  if (filter_NS)    df <- df %>% filter(NS != 1)
  if (remove_fixed) df <- df %>% filter(AF != 1)

  df <- df %>% filter(ABSLEN < max_len)

  df <- df %>%
    mutate(
      TYPE = case_when(
        LEN == 0             ~ "SNP",
        LEN > 50             ~ "Structural Insertion",
        LEN > 0 & LEN <= 50  ~ "Small Insertion",
        LEN < -50            ~ "Structural Deletion",
        LEN < 0 & LEN >= -50 ~ "Small Deletion",
        TRUE ~ NA_character_
      ),
      TYPE = factor(TYPE, levels = c("SNP",
                                     "Small Insertion",
                                     "Small Deletion",
                                     "Structural Insertion",
                                     "Structural Deletion"))
    )

  return(df)
}

variants_clean <- process_variants(
  variants,
  sample_cols       = sample_cols,
  missing_threshold = 0.9
)

############################################################
# 3. GRANGES BUILDER
############################################################

make_granges <- function(df) {
  end_pos <- ifelse(df$LEN < 0,
                    df$POS + abs(df$LEN),
                    df$POS)
  GRanges(seqnames = df$CHR,
          ranges   = IRanges(start = df$POS, end = end_pos),
          LEN      = df$LEN)
}

############################################################
# 4. OPTIONAL BED FILTER
############################################################

# filter_by_bed <- function(df, bed_file) {
#   bed <- read.delim(bed_file, header = FALSE, stringsAsFactors = FALSE)
#   colnames(bed)[1:min(6, ncol(bed))] <- c("CHR","START","END","NAME","SCORE","STRAND")[1:min(6, ncol(bed))]
#   var_gr <- make_granges(df)
#   bed_gr <- GRanges(seqnames = bed$CHR,
#                     ranges   = IRanges(start = bed$START + 1, end = bed$END))
#   hits <- findOverlaps(var_gr, bed_gr)
#   df[unique(queryHits(hits)), ]
# }

############################################################
# 5. SUMMARY EXPORTS -> output_2/summary_tables/
############################################################

write_variant_summaries <- function(df, out_dir, prefix) {

  base_path <- file.path(out_dir, prefix)

  write_csv(df %>% count(TYPE),
            paste0(base_path, "_variant_type_counts.csv"))

  write_csv(df %>%
              group_by(TYPE) %>%
              summarise(mean_AF   = mean(AF, na.rm = TRUE),
                        median_AF = median(AF, na.rm = TRUE),
                        n         = n()),
            paste0(base_path, "_AF_summary.csv"))

  write_csv(df %>%
              filter(abs(LEN) > 50) %>%
              mutate(SVTYPE = ifelse(LEN > 0, "Insertion", "Deletion")) %>%
              count(SVTYPE),
            paste0(base_path, "_SV_counts.csv"))

  singletons <- df %>% group_by(TYPE, AC) %>% summarise(n = n(), .groups = "drop")
  write_csv(singletons, paste0(base_path, "_singletons.csv"))

  for (vtype in c("Small Insertion","Small Deletion",
                   "Structural Insertion","Structural Deletion")) {
    slug <- gsub(" ", "_", vtype)
    stats <- df %>%
      filter(TYPE == vtype) %>%
      summarise(median_LEN = median(LEN, na.rm = TRUE),
                min_LEN    = min(LEN,    na.rm = TRUE),
                max_LEN    = max(LEN,    na.rm = TRUE))
    write_csv(stats, paste0(base_path, "_", slug, "_length_stats.csv"))
  }
}

write_variant_summaries(variants_clean, DIR_SUMMARIES, "all_variants")

############################################################
# 6. CORE VARIANT PLOTS -> output_2/core_plots/
############################################################

# Variant types
ggsave(file.path(DIR_PLOTS, "variant_types.tiff"),
       ggplot(variants_clean, aes(TYPE, fill = TYPE)) +
         geom_bar() +
         geom_text(stat = "count",
                   aes(label = after_stat(count)),
                   vjust = -0.3, size = 6) +
         scale_fill_manual(values = setNames(pals[1:5],
                                             levels(variants_clean$TYPE))) +
         theme_minimal(base_size = 20) +
         theme(axis.text.x     = element_text(angle = 45, hjust = 1),
               legend.position = "none"),
       width = 10, height = 10, dpi = 300, device = "tiff")

# SV length distribution
sv_data <- variants_clean %>%
  filter(abs(LEN) > 50) %>%
  mutate(SVTYPE = ifelse(LEN > 0, "Insertion", "Deletion"),
         absLEN = abs(LEN))

ggsave(file.path(DIR_PLOTS, "sv_length_distribution.tiff"),
       ggplot(sv_data, aes(absLEN, fill = SVTYPE)) +
         geom_histogram(bins = 40, colour = "white", linewidth = 0.2) +
         scale_fill_manual(values = c("Insertion" = pals[1],
                                      "Deletion"  = pals[5])) +
         theme_minimal(base_size = 20) +
         theme(legend.position = "bottom"),
       width = 10, height = 8, dpi = 300, device = "tiff")

# AF distribution
ggsave(file.path(DIR_PLOTS, "AF_distribution.tiff"),
       ggplot(variants_clean, aes(AF, fill = TYPE)) +
         geom_histogram(binwidth = 0.05, colour = "white", linewidth = 0.2) +
         scale_fill_manual(values = setNames(pals[1:5],
                                             levels(variants_clean$TYPE))) +
         theme_minimal(base_size = 20) +
         theme(legend.position = "bottom"),
       width = 12, height = 6, dpi = 300, device = "tiff")

############################################################
# 7. GOI ANALYSIS -> output_2/goi_analysis/
############################################################

analyse_GOI <- function(df, gene_bed, out_dir, prefix,
                        promoter_upstream   = 2000,
                        promoter_downstream = 500) {

  base_path <- file.path(out_dir, prefix)

  genes <- read.delim(gene_bed, header = FALSE, stringsAsFactors = FALSE)
  colnames(genes)[1:min(6, ncol(genes))] <- c("CHR","START","END","GENE","SCORE","STRAND")[1:min(6, ncol(genes))]

  gene_strand <- if ("STRAND" %in% colnames(genes) && all(genes$STRAND %in% c("+", "-", "*"))) {
    genes$STRAND
  } else {
    "*"
  }

  gene_gr <- GRanges(seqnames = genes$CHR,
                     ranges   = IRanges(start = genes$START + 1,
                                        end   = genes$END),
                     strand   = gene_strand,
                     gene     = genes$GENE)

  upstream_gr   <- flank(gene_gr, width = promoter_upstream,   start = TRUE)
  downstream_gr <- flank(gene_gr, width = promoter_downstream, start = FALSE)

  gene_gr_extended      <- punion(punion(gene_gr, upstream_gr), downstream_gr)
  gene_gr_extended$gene <- gene_gr$gene

  var_gr <- make_granges(df)
  hits   <- findOverlaps(var_gr, gene_gr_extended, ignore.strand = TRUE)

  GOI_df <- df[queryHits(hits), ] %>%
    mutate(gene = gene_gr_extended$gene[subjectHits(hits)])

  write_csv(GOI_df %>% count(gene),
            paste0(base_path, "_counts.csv"))

  sum_goi <- GOI_df %>%
    select(CHR, POS, gene, TYPE) %>%
    unique() %>%
    group_by(gene, TYPE) %>%
    summarise(n = n(), .groups = "drop")
  write_csv(sum_goi, paste0(base_path, "_summary.csv"))

  return(GOI_df)
}

# Note: set promoter_upstream/downstream to 0 if GOI_BED already includes flanks
goi_df <- analyse_GOI(variants_clean,
                      GOI_BED, DIR_GOI, "GOI",
                      promoter_upstream   = 2000,
                      promoter_downstream = 500)

############################################################
# 8. LDH ANALYSIS -> output_2/ldh_analysis/
############################################################

ldh_df <- analyse_GOI(variants_clean,
                      LDH_BED, DIR_LDH, "LDH",
                      promoter_upstream   = 100,
                      promoter_downstream = 100)

############################################################
# 9. COMPLEX LOCI ANALYSIS -> output_2/05_complex_loci/
############################################################

analyse_complex_loci <- function(df,
                                 sample_cols,
                                 gff_file,
                                 out_dir,
                                 window_size  = 200,
                                 buffer       = 200,
                                 min_alleles  = 2,
                                 min_span     = 1000,
                                 prefix       = "complex") {

  base_path <- file.path(out_dir, prefix)

  df <- df %>%
    rowwise() %>%
    mutate(
      all_alleles = list(c(str_split(ALT, ",")[[1]], REF)),
      END         = ifelse(LEN < 0, POS + abs(LEN), POS + LEN)
    ) %>%
    ungroup() %>%
    mutate(
      n_site_alleles = map_int(all_alleles, length),
      n_missing      = rowSums(across(all_of(sample_cols),
                                      ~ . %in% c(".", NA))),
      missing_frac   = n_missing / length(sample_cols)
    ) %>%
    arrange(CHR, POS)

  df <- df %>%
    group_by(CHR) %>%
    mutate(cluster = cumsum(c(1, diff(POS) > window_size))) %>%
    ungroup()

  complex_loci <- df %>%
    group_by(CHR, cluster) %>%
    summarise(
      n_alleles    = sum(n_site_alleles, na.rm = TRUE),
      start        = min(POS),
      end          = max(END),
      span         = end - start,
      mean_missing = mean(missing_frac, na.rm = TRUE),
      n_sites      = n(),
      .groups      = "drop"
    ) %>%
    filter(n_alleles >= min_alleles, span >= min_span) %>%
    mutate(start_buffered = start - buffer,
           end_buffered   = end   + buffer)

  complex_gr <- GRanges(
    seqnames     = complex_loci$CHR,
    ranges       = IRanges(start = complex_loci$start_buffered,
                           end   = complex_loci$end_buffered),
    n_alleles    = complex_loci$n_alleles,
    mean_missing = complex_loci$mean_missing
  )

  gff <- read.delim(gff_file, header = FALSE, sep = "\t", comment.char = "#", stringsAsFactors = FALSE)
  colnames(gff) <- c("seqid","source","type","start","end",
                     "score","strand","phase","attributes")

  genes <- gff %>%
    filter(type == "gene") %>%
    mutate(
      gene_id   = sub("^gene-", "", str_match(attributes, "ID=([^;]+)")[, 2]),
      gene_name = str_match(attributes, "Name=([^;]+)")[, 2]
    ) %>%
    group_by(seqid, strand, gene_id, gene_name) %>%
    summarise(
      start_buffered = pmax(min(start) - buffer, 1),
      end_buffered   = max(end) + buffer,
      .groups        = "drop"
    )

  gene_gr <- GRanges(
    seqnames  = genes$seqid,
    ranges    = IRanges(start = genes$start_buffered,
                        end   = genes$end_buffered),
    gene_id   = genes$gene_id,
    gene_name = genes$gene_name
  )

  hits <- findOverlaps(complex_gr, gene_gr)

  complex_with_genes <- data.frame(
    complex_loci[queryHits(hits), ],
    gene_id   = gene_gr$gene_id[subjectHits(hits)],
    gene_name = gene_gr$gene_name[subjectHits(hits)]
  )

  complex_with_genes_collapsed <- complex_with_genes %>%
    group_by(CHR, cluster, start, end, span, n_alleles, mean_missing, n_sites) %>%
    summarise(
      gene_ids   = paste(unique(gene_id),                    collapse = ","),
      gene_names = paste(unique(gene_name[!is.na(gene_name)]), collapse = ","),
      .groups    = "drop"
    )

  write_csv(complex_with_genes_collapsed, paste0(base_path, "_summary.csv"))
  return(complex_with_genes_collapsed)
}

complex_df <- analyse_complex_loci(
  variants_clean %>% filter(abs(LEN) > 1000),
  sample_cols,
  GFF_FILE,
  DIR_COMPLEX,
  window_size = 200,
  buffer      = 500,
  min_alleles = 2,
  min_span    = 1000,
  prefix      = "pv_complex"
)

############################################################
# 10. LOAD GENOMIC REGION BED FILES
############################################################

region_files <- list(
  Centromere                 = file.path(BED_DIR, "Pv4_Centromere.bed"),
  Internal_Hypervariable     = file.path(BED_DIR, "Pv4_InternalHypervariable.bed"),
  Subtelomeric_Hypervariable = file.path(BED_DIR, "Pv4_SubtelomericHypervariable.bed"),
  Core_Genome                = file.path(BED_DIR, "Pv4_Core.bed"),
  Coding_Regions             = file.path(BED_DIR, "Pv4_Coding.bed")
)

load_region_granges <- function(bed_file, region_name) {
  bed <- read.delim(bed_file, header = FALSE, stringsAsFactors = FALSE)
  colnames(bed)[1:3] <- c("CHR","START","END")
  GRanges(seqnames = bed$CHR,
          ranges   = IRanges(start = bed$START + 1, end = bed$END),
          region   = region_name)
}

region_gr_list <- lapply(names(region_files), function(n) {
  load_region_granges(region_files[[n]], n)
})
names(region_gr_list) <- names(region_files)

############################################################
# 11. MAP VARIANTS TO REGIONS -> output_2/regional_analysis/
############################################################

variant_gr <- make_granges(variants_clean)

assign_variants_to_regions <- function(var_gr, region_gr_list) {
  results <- list()
  for (region_name in names(region_gr_list)) {
    hits <- findOverlaps(var_gr, region_gr_list[[region_name]])
    if (length(hits) > 0) {
      df_region              <- variants_clean[queryHits(hits), ]
      df_region$REGION       <- region_name
      results[[region_name]] <- df_region
    }
  }
  bind_rows(results)
}

variants_by_region <- assign_variants_to_regions(variant_gr, region_gr_list) %>%
  mutate(signed_LEN = LEN)

type_counts_summary <- variants_by_region %>%
  group_by(REGION, TYPE) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(REGION) %>%
  mutate(percent = n / sum(n) * 100) %>%
  ungroup()

write_csv(type_counts_summary,
          file.path(DIR_REGIONS, "variant_type_counts_by_region_summary.csv"))

cat("Variants per region:\n")
print(type_counts_summary %>% group_by(REGION) %>% summarise(n = sum(n)))

############################################################
# 12. REGIONAL PLOTS -> output_2/regional_analysis/
############################################################

# Signed SV length by region
ggsave(file.path(DIR_REGIONS, "multipanel_signed_SV_by_region.tiff"),
       ggplot(variants_by_region %>% filter(TYPE != "SNP"),
              aes(x = signed_LEN, fill = TYPE)) +
         geom_histogram(bins = 50, color = "black") +
         facet_wrap(~ REGION, scales = "free_y") +
         scale_fill_manual(values = setNames(pals[1:5],
                                             levels(variants_clean$TYPE))) +
         theme_minimal(base_size = 18) +
         labs(title = "Signed SV length distribution by genome region",
              x     = "SV length (deletions negative, insertions positive)",
              y     = "Count"),
       width = 14, height = 10, dpi = 300, device = "tiff")

# Variant type counts by region (stacked bar)
ggsave(file.path(DIR_REGIONS, "multipanel_variant_types_counts_by_region.tiff"),
       ggplot(type_counts_summary,
              aes(x = gsub("_", " ", REGION), y = n, fill = TYPE)) +
         geom_bar(stat = "identity", position = "stack") +
         scale_fill_manual(values = setNames(pals[1:5],
                                             levels(variants_clean$TYPE))) +
         scale_y_continuous(labels = comma_format()) +
         theme_minimal(base_size = 16) +
         theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
         labs(title = "Variant type counts by genome region",
              y = "Count of variants", x = ""),
       width = 14, height = 10, dpi = 300, device = "tiff")

# Variant types faceted by region
ggsave(file.path(DIR_REGIONS, "multipanel_variant_types_by_region.tiff"),
       ggplot(variants_by_region, aes(TYPE, fill = TYPE)) +
         geom_bar() +
         facet_wrap(~ REGION, scales = "free_y") +
         scale_fill_manual(values = setNames(pals[1:5],
                                             levels(variants_clean$TYPE))) +
         theme_minimal(base_size = 18) +
         theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
         labs(title = "Variant types by genome region"),
       width = 14, height = 10, dpi = 300, device = "tiff")

# AF distribution by region
ggsave(file.path(DIR_REGIONS, "multipanel_AF_by_region.tiff"),
       ggplot(variants_by_region, aes(AF, fill = TYPE)) +
         geom_histogram(binwidth = 0.05, color = "black") +
         facet_wrap(~ REGION) +
         scale_fill_manual(values = setNames(pals[1:5],
                                             levels(variants_clean$TYPE))) +
         theme_minimal(base_size = 18) +
         labs(title = "Allele frequency by genome region"),
       width = 14, height = 10, dpi = 300, device = "tiff")

############################################################
# 13. SV GENOMIC DISTRIBUTION -> output_2/chromosomal_sv_density/
############################################################

sv_chr <- variants %>%
  filter(SVTYPE %in% c("INS","DEL"),
         grepl("^PvP01_[0-9]{2}_v1$", CHR)) %>%
  mutate(
    SVLEN     = as.numeric(SVLEN),
    size_bin  = case_when(
      abs(SVLEN) < 50                          ~ "<50 bp",
      abs(SVLEN) >= 50  & abs(SVLEN) < 200    ~ "50-200 bp",
      abs(SVLEN) >= 200 & abs(SVLEN) < 1000   ~ "200-1000 bp",
      abs(SVLEN) >= 1000                       ~ ">1000 bp"
    ),
    size_bin  = factor(size_bin,
                       levels = c("<50 bp","50-200 bp","200-1000 bp",">1000 bp")),
    CHR_label = gsub("PvP01_", "Chr ", gsub("_v1", "", CHR))
  )

size_cols <- c("<50 bp"      = pals[1],
               "50-200 bp"   = pals[5],
               "200-1000 bp" = pals[6],
               ">1000 bp"    = pals[10])

p_sv_density <- ggplot(sv_chr, aes(x = POS / 1e6, fill = size_bin)) +
  geom_histogram(binwidth = 0.05, colour = NA, alpha = 0.9) +
  facet_grid(SVTYPE ~ CHR_label, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = size_cols, name = "SV size") +
  scale_x_continuous(labels = scales::comma_format(suffix = " Mb")) +
  labs(x = "Chromosomal position (Mb)", y = "Count",
       title = "Structural variant density across P. vivax (PvP01) chromosomes") +
  theme_bw(base_size = 11) +
  theme(strip.background  = element_rect(fill = "grey92", colour = "grey60"),
        strip.text        = element_text(size = 8, face = "bold"),
        axis.text.x       = element_text(angle = 45, hjust = 1, size = 7),
        legend.position   = "bottom",
        panel.spacing.x   = unit(0.15, "lines"),
        panel.spacing.y   = unit(0.4,  "lines"))

ggsave(file.path(DIR_DENSITY, "sv_density_by_chr.pdf"),
       p_sv_density, width = 18, height = 6)

ggsave(file.path(DIR_DENSITY, "sv_density_by_chr.png"),
       p_sv_density, width = 18, height = 6, dpi = 300)

# SV length distribution (log scale)
sv_len <- variants %>%
  filter(SVTYPE %in% c("INS","DEL")) %>%
  mutate(SVLEN = as.numeric(SVLEN)) %>%
  filter(!is.na(SVLEN))

ggsave(file.path(DIR_DENSITY, "sv_length_dist.png"),
       ggplot(sv_len, aes(x = abs(SVLEN), fill = SVTYPE)) +
         geom_histogram(bins = 60, colour = NA, alpha = 0.9) +
         facet_wrap(~ SVTYPE, ncol = 1, scales = "free_y") +
         scale_fill_manual(values = c("INS" = pals[1], "DEL" = pals[5]),
                           guide  = "none") +
         scale_x_log10(breaks = c(1, 10, 50, 200, 500, 1000, 5000),
                       labels = c("1","10","50","200","500","1 kb","5 kb")) +
         annotation_logticks(sides = "b") +
         labs(x = "SV length (bp, log scale)", y = "Count") +
         theme_bw(base_size = 12) +
         theme(strip.background = element_rect(fill = "grey92", colour = "grey60"),
               strip.text       = element_text(size = 11, face = "bold"),
               panel.spacing    = unit(0.5, "lines")),
       width = 8, height = 6, dpi = 300)

############################################################
# 14. SV FOLD ENRICHMENT -> output_2/sv_enrichment/
############################################################

sv_enrich <- variants %>%
  filter(SVTYPE %in% c("INS","DEL"),
         grepl("^PvP01_[0-9]{2}_v1$", CHR)) %>%
  mutate(
    SVLEN     = as.numeric(SVLEN),
    window    = floor(POS / 10000) * 10000,
    CHR_label = gsub("PvP01_", "Chr ", gsub("_v1", "", CHR))
  ) %>%
  filter(!is.na(SVLEN)) %>%
  group_by(CHR_label, window, SVTYPE) %>%
  summarise(n_sv = n(), .groups = "drop") %>%
  group_by(CHR_label, SVTYPE) %>%
  mutate(mean_rate       = mean(n_sv),
         fold_enrichment = n_sv / mean_rate) %>%
  ungroup()

# Line plot
p_enrich_line <- ggplot(sv_enrich, aes(x = window / 1e6, y = fold_enrichment,
                                       colour = SVTYPE)) +
  geom_hline(yintercept = 1, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.4, alpha = 0.6) +
  geom_point(size = 0.8, alpha = 0.8) +
  facet_grid(SVTYPE ~ CHR_label, scales = "free_x", space = "free_x") +
  scale_colour_manual(values = c("INS" = pals[1], "DEL" = pals[5]),
                      guide  = "none") +
  scale_x_continuous(labels = scales::comma_format(suffix = "Mb")) +
  scale_y_continuous(trans   = "log2",
                     breaks  = c(0.25, 0.5, 1, 2, 4, 8),
                     labels  = c("0.25x","0.5x","1x","2x","4x","8x")) +
  labs(x = "Chromosomal position (Mb)",
       y = "Fold enrichment over chr mean (log2)",
       title = "SV fold enrichment per 10 kb window") +
  theme_bw(base_size = 10) +
  theme(strip.background = element_rect(fill = "grey92", colour = "grey60"),
        strip.text       = element_text(size = 7, face = "bold"),
        axis.text.x      = element_text(angle = 45, hjust = 1, size = 6),
        panel.spacing.x  = unit(0.1, "lines"),
        panel.spacing.y  = unit(0.4, "lines"))

ggsave(file.path(DIR_ENRICH, "sv_fold_enrichment.pdf"),
       p_enrich_line, width = 20, height = 5)

ggsave(file.path(DIR_ENRICH, "sv_fold_enrichment.png"),
       p_enrich_line, width = 20, height = 5, dpi = 300)

# Area plot (per chromosome)
p_enrich_area <- ggplot(sv_enrich, aes(x = window / 1e6, y = fold_enrichment,
                                       fill = SVTYPE)) +
  geom_hline(yintercept = 1, linetype = "dashed",
             colour = "grey60", linewidth = 0.3) +
  geom_area(alpha = 0.7, colour = NA) +
  geom_line(aes(colour = SVTYPE), linewidth = 0.3, alpha = 0.9) +
  facet_grid(CHR_label ~ SVTYPE, scales = "free_x", space = "free_x") +
  scale_fill_manual(values   = c("INS" = pals[1], "DEL" = pals[5]),
                    guide    = "none") +
  scale_colour_manual(values = c("INS" = pals[1], "DEL" = pals[5]),
                      guide  = "none") +
  scale_x_continuous(labels  = scales::comma_format(suffix = " Mb"),
                     expand  = c(0, 0)) +
  scale_y_continuous(breaks  = c(0, 1, 2, 4),
                     labels  = c("0x","1x","2x","4x"),
                     expand  = c(0, 0)) +
  labs(x = "Chromosomal position (Mb)",
       y = "Fold enrichment",
       title = "SV fold enrichment per 10 kb window") +
  theme_bw(base_size = 10) +
  theme(strip.background   = element_rect(fill = "grey92", colour = "grey60"),
        strip.text.y       = element_text(size = 7, face = "bold", angle = 0),
        strip.text.x       = element_text(size = 9, face = "bold"),
        axis.text.x        = element_text(size = 7),
        axis.text.y        = element_text(size = 6),
        panel.spacing.x    = unit(0.8, "lines"),
        panel.spacing.y    = unit(0.1, "lines"),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank())

ggsave(file.path(DIR_ENRICH, "sv_fold_enrichment_coverage.pdf"),
       p_enrich_area, width = 10, height = 14)

ggsave(file.path(DIR_ENRICH, "sv_fold_enrichment_coverage.png"),
       p_enrich_area, width = 10, height = 14, dpi = 300)

############################################################
# 15. SV ENRICHMENT BED EXPORT -> output_2/sv_enrichment/
############################################################

# Dynamically load exact PvP01_01_v1..PvP01_14_v1 lengths from the FASTA index
chr_limits <- read.delim(FAI_FILE, header = FALSE, stringsAsFactors = FALSE)[, 1:2] %>%
  setNames(c("CHR", "chr_max")) %>%
  dplyr::filter(grepl("^PvP01_[0-9]{2}_v1$", CHR)) %>%
  dplyr::mutate(
    chr_num   = as.integer(gsub("PvP01_0*([0-9]+)_v1", "\\1", CHR)),
    chr_start = 10000,
    chr_end   = chr_max - 10000
  ) %>%
  dplyr::select(chr_num, chr_max, chr_start, chr_end) %>%
  dplyr::arrange(chr_num)

sv_bed <- variants %>%
  filter(SVTYPE %in% c("INS","DEL"),
         grepl("^PvP01_[0-9]{2}_v1$", CHR)) %>%
  mutate(
    SVLEN   = abs(as.numeric(SVLEN)),
    window  = floor(POS / 100000) * 100000,
    chr_num = as.integer(gsub("PvP01_0*([0-9]+)_v1", "\\1", CHR))
  ) %>%
  filter(!is.na(SVLEN)) %>%
  group_by(chr_num, window, SVTYPE) %>%
  summarise(n_sv = n(), .groups = "drop") %>%
  group_by(chr_num, SVTYPE) %>%
  mutate(mean_rate       = mean(n_sv),
         fold_enrichment = ifelse(mean_rate > 0, n_sv / mean_rate, 0)) %>%
  ungroup() %>%
  group_by(chr_num, window) %>%
  summarise(fold_enrichment = mean(fold_enrichment), .groups = "drop") %>%
  mutate(start = window, end = window + 100000) %>%
  left_join(chr_limits, by = "chr_num") %>%
  mutate(start = pmax(start, chr_start),
         end   = pmin(end,   chr_end)) %>%
  filter(start < end) %>%
  mutate(sv_class = case_when(
    fold_enrichment == 0   ~ "low",
    fold_enrichment <  1.0 ~ "low",
    fold_enrichment <  2.0 ~ "mid",
    fold_enrichment <  3.0 ~ "high",
    fold_enrichment >= 3.0 ~ "hotspot"
  ))

write.table(
  sv_bed %>%
    mutate(start = format(start, scientific = FALSE, trim = TRUE),
           end   = format(end,   scientific = FALSE, trim = TRUE),
           label = sv_class) %>%
    select(chr_num, start, end, label),
  file.path(DIR_ENRICH, "sv_enrichment.bed"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE
)

idmap <- data.frame(
  label  = c("low",   "mid",    "high",   "hotspot"),
  short  = c("LOW",   "MED",    "HIGH",   "HOTSPOT"),
  colour = c("#FFF",  pals[8],  pals[3],  pals[10])
)

write.table(idmap, file.path(DIR_ENRICH, "sv_enrichment.idmap"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

############################################################
# END
###########################################################