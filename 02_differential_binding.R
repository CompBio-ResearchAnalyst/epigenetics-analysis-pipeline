# ==============================================================================
# ChIP-Seq / CUT&RUN Downstream Analysis - Differential Binding
# Author: CompBio-ResearchAnalyst
#
# Description:
#   Downstream analysis pipeline for ChIP-seq or CUT&RUN data. Performs
#   consensus peak set construction, differential binding analysis (DiffBind +
#   DESeq2), peak annotation (ChIPseeker), functional enrichment (clusterProfiler),
#   and de novo motif enrichment via HOMER.
#
# Input:  BAM files + MACS2 peak files from 01_chipseq_upstream.sh
# Output: Differential binding results, annotated peaks, enrichment plots
#
# Requires: R 4.x, DiffBind >= 3.0 (Bioconductor)
# ==============================================================================

# ------------------------------------------------------------------------------
# SECTION 0: CONFIGURATION - Edit before running
# ------------------------------------------------------------------------------

# --- Sample sheet ---
# CSV with columns: SampleID, Condition, Replicate, bamReads, Peaks, [bamControl]
# bamControl (input/IgG BAM) is optional but strongly recommended
# Example row: ChIP_Cond1_Rep1,Condition1,1,bam/sample1_dedup.bam,peaks/sample1_peaks.narrowPeak,bam/input.bam
SAMPLE_SHEET    <- "chipseq_sample_sheet.csv"   # path to your sample sheet

# --- Analysis parameters ---
CONDITION_COL   <- "Condition"        # column in sample sheet defining groups
CONDITION_A     <- "YOUR_CONDITION_A" # e.g. "Treatment"
CONDITION_B     <- "YOUR_CONDITION_B" # e.g. "Control"
FDR_CUTOFF      <- 0.05              # adjusted p-value cutoff
FC_CUTOFF       <- 1.5               # fold change cutoff for significance
MIN_OVERLAP     <- 2                 # min samples a peak must appear in for consensus set

# --- Genome annotation ---
# Change to matching TxDb + org package for your genome
# hg38: TxDb.Hsapiens.UCSC.hg38.knownGene + org.Hs.eg.db
# mm10: TxDb.Mmusculus.UCSC.mm10.knownGene + org.Mm.eg.db
TXDB_PKG        <- "TxDb.Hsapiens.UCSC.hg38.knownGene"
ORG_PKG         <- "org.Hs.eg.db"
GENOME_ANNOTR   <- "hg38"

# --- HOMER motif analysis ---
# Requires HOMER installed: http://homer.ucsd.edu/homer/
# Set to FALSE to skip if HOMER is not available
RUN_HOMER       <- TRUE
HOMER_PATH      <- Sys.which("findMotifsGenome.pl")   # auto-detected if in PATH
HOMER_GENOME    <- "hg38"   # must match installed HOMER genome

# --- Output ---
OUTPUT_DIR      <- "diffbind_outputs"

set.seed(42)

# ------------------------------------------------------------------------------
# SECTION 1: PACKAGE SETUP
# ------------------------------------------------------------------------------
if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")

cran_pkgs <- c("ggplot2", "patchwork", "dplyr", "RColorBrewer",
               "pheatmap", "ggrepel", "VennDiagram")
bioc_pkgs <- c("DiffBind", "DESeq2", "ChIPseeker",
               "clusterProfiler", "enrichplot",
               "TxDb.Hsapiens.UCSC.hg38.knownGene",
               "org.Hs.eg.db", "GenomicRanges",
               "GenomeInfoDb", "AnnotationDbi")

for (pkg in cran_pkgs) {
  if (!require(pkg, character.only = TRUE)) install.packages(pkg)
}
for (pkg in bioc_pkgs) {
  if (!require(pkg, character.only = TRUE))
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
}

library(DiffBind);    library(DESeq2);       library(ChIPseeker)
library(clusterProfiler); library(enrichplot)
library(ggplot2);     library(patchwork);    library(dplyr)
library(pheatmap);    library(ggrepel);      library(RColorBrewer)
library(GenomicRanges)

# Load genome-specific packages dynamically
suppressPackageStartupMessages({
  library(TXDB_PKG,    character.only = TRUE)
  library(ORG_PKG,     character.only = TRUE)
})
txdb <- get(TXDB_PKG)
orgdb <- get(ORG_PKG)

dir.create(OUTPUT_DIR,                                        showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "plots"),   recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "motifs"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "beds"),    recursive = TRUE, showWarnings = FALSE)

cat("Output directory:", OUTPUT_DIR, "\n")

# ------------------------------------------------------------------------------
# SECTION 2: DIFFBIND - CONSENSUS PEAK SET + COUNT MATRIX
# ------------------------------------------------------------------------------
cat("\n=== SECTION 2: DIFFBIND SETUP ===\n")

# Load sample sheet
# DiffBind expects columns: SampleID, Condition, Replicate, bamReads, Peaks
# Optional: bamControl (input BAM), PeakCaller (default: "macs")
dba_obj <- dba(sampleSheet = SAMPLE_SHEET)

cat("Samples loaded:\n")
print(dba_obj)

# Consensus peak set - peaks present in >= MIN_OVERLAP samples
# This filters out sample-specific noise while retaining reproducible peaks
dba_obj <- dba.count(
  dba_obj,
  bUseSummarizeOverlaps = TRUE,   # more accurate read counting
  minOverlap             = MIN_OVERLAP
)

cat("\nConsensus peaks:", dba.show(dba_obj)$Intervals[1], "\n")

# PCA + correlation heatmap - check sample clustering before DE analysis
p_pca  <- dba.plotPCA(dba_obj, attributes = DBA_CONDITION, label = DBA_ID)
p_heat <- dba.plotHeatmap(dba_obj)

png(file.path(OUTPUT_DIR, "plots", "sample_correlation_heatmap.png"),
    width = 800, height = 700, res = 150)
dba.plotHeatmap(dba_obj)
dev.off()

png(file.path(OUTPUT_DIR, "plots", "sample_pca.png"),
    width = 700, height = 600, res = 150)
dba.plotPCA(dba_obj, attributes = DBA_CONDITION, label = DBA_ID)
dev.off()

# ------------------------------------------------------------------------------
# SECTION 3: DIFFERENTIAL BINDING - DESeq2
# ------------------------------------------------------------------------------
# DESeq2 within DiffBind is the recommended method:
# - Models count data as negative binomial
# - Handles overdispersion from ChIP-seq peak counts
# - Applies library size normalization internally
# - shrinkage estimator (apeglm) for more reliable log2FC estimates
# ------------------------------------------------------------------------------
cat("\n=== SECTION 3: DIFFERENTIAL BINDING (DESeq2) ===\n")

# Define contrast: Condition A vs Condition B
dba_obj <- dba.contrast(
  dba_obj,
  categories = DBA_CONDITION,
  minMembers = 2
)

# Run DESeq2 differential binding
dba_obj <- dba.analyze(
  dba_obj,
  method = DBA_DESEQ2,
  bBlacklist = FALSE    # blacklist filtering already done upstream
)

cat("Analysis complete.\n")
print(dba_obj)

# Extract results
db_results <- dba.report(
  dba_obj,
  method    = DBA_DESEQ2,
  th        = 1,         # return all peaks - filter manually below
  bNormalized = TRUE,
  bCounts   = TRUE
)

db_df <- as.data.frame(db_results)
cat("Total peaks tested:", nrow(db_df), "\n")

# Apply significance filters
db_df$significant <- abs(db_df$Fold) >= log2(FC_CUTOFF) &
                     db_df$FDR       <= FDR_CUTOFF

db_sig <- db_df[db_df$significant, ]
db_gained <- db_sig[db_sig$Fold > 0, ]   # enriched in Condition A
db_lost   <- db_sig[db_sig$Fold < 0, ]   # enriched in Condition B

cat("Significant peaks (FDR <", FDR_CUTOFF, ", |FC| >", FC_CUTOFF, "):", nrow(db_sig), "\n")
cat("  Gained (", CONDITION_A, "):", nrow(db_gained), "\n")
cat("  Lost   (", CONDITION_B, "):", nrow(db_lost), "\n")

# Save full results
write.csv(db_df,  file.path(OUTPUT_DIR, "tables", "diffbind_all_peaks.csv"),     row.names = FALSE)
write.csv(db_sig, file.path(OUTPUT_DIR, "tables", "diffbind_significant.csv"),   row.names = FALSE)

# --- Volcano plot ---
volcano_df <- db_df
volcano_df$label <- ifelse(
  volcano_df$significant &
  rank(-abs(volcano_df$Fold)) <= 20,
  paste0(volcano_df$seqnames, ":", volcano_df$start),
  ""
)

p_volcano <- ggplot(volcano_df,
                    aes(x = Fold, y = -log10(FDR),
                        color = significant)) +
  geom_point(alpha = 0.6, size = 1.5) +
  geom_hline(yintercept = -log10(FDR_CUTOFF),
             linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = c(-log2(FC_CUTOFF), log2(FC_CUTOFF)),
             linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c("grey70", "firebrick")) +
  geom_text_repel(aes(label = label), size = 2.5, max.overlaps = 15) +
  labs(title    = paste("Differential Binding:", CONDITION_A, "vs", CONDITION_B),
       x        = "log2 Fold Change",
       y        = "-log10(FDR)",
       color    = "Significant") +
  theme_minimal(base_size = 12)
ggsave(file.path(OUTPUT_DIR, "plots", "volcano_plot.png"),
       p_volcano, width = 9, height = 7, dpi = 300)

# --- MA plot ---
png(file.path(OUTPUT_DIR, "plots", "ma_plot.png"),
    width = 800, height = 600, res = 150)
dba.plotMA(dba_obj, method = DBA_DESEQ2, th = FDR_CUTOFF)
dev.off()

# --- Heatmap of significant peaks ---
if (nrow(db_sig) > 1 && nrow(db_sig) <= 2000) {
  count_cols <- grep("^Reads", colnames(db_df), value = TRUE)
  if (length(count_cols) > 0) {
    mat <- as.matrix(db_sig[, count_cols])
    mat_scaled <- t(scale(t(log2(mat + 1))))
    pheatmap(
      mat_scaled,
      show_rownames  = FALSE,
      cluster_rows   = TRUE,
      cluster_cols   = TRUE,
      color          = colorRampPalette(c("steelblue","white","firebrick"))(50),
      main           = paste("Significant DB Peaks (n =", nrow(db_sig), ")"),
      filename       = file.path(OUTPUT_DIR, "plots", "significant_peaks_heatmap.png"),
      width = 8, height = 7
    )
  }
}

# Checkpoint
saveRDS(dba_obj, file.path(OUTPUT_DIR, "dba_object.rds"))

# ------------------------------------------------------------------------------
# SECTION 4: PEAK ANNOTATION - ChIPseeker
# ------------------------------------------------------------------------------
# Annotates peaks relative to genomic features: promoter, intron, exon,
# intergenic, UTR. Reports TSS distance for each peak.
# ------------------------------------------------------------------------------
cat("\n=== SECTION 4: PEAK ANNOTATION (ChIPseeker) ===\n")

# Convert significant peaks to GRanges
sig_gr <- makeGRangesFromDataFrame(db_sig,
  keep.extra.columns = TRUE,
  seqnames.field = "seqnames",
  start.field    = "start",
  end.field      = "end"
)

# Annotate
peak_anno <- annotatePeak(
  sig_gr,
  tssRegion    = c(-3000, 3000),
  TxDb         = txdb,
  annoDb       = ORG_PKG,
  verbose      = FALSE
)

anno_df <- as.data.frame(peak_anno)
write.csv(anno_df,
          file.path(OUTPUT_DIR, "tables", "annotated_significant_peaks.csv"),
          row.names = FALSE)
cat("Annotated peaks saved.\n")

# Feature distribution pie chart
png(file.path(OUTPUT_DIR, "plots", "peak_feature_distribution.png"),
    width = 700, height = 600, res = 150)
plotAnnoPie(peak_anno, main = "Genomic Feature Distribution")
dev.off()

# TSS distance bar chart
png(file.path(OUTPUT_DIR, "plots", "tss_distance_distribution.png"),
    width = 800, height = 500, res = 150)
plotDistToTSS(peak_anno,
              title = "Distribution of Peaks Relative to TSS")
dev.off()

# Annotate full result set too
all_gr <- makeGRangesFromDataFrame(db_df,
  keep.extra.columns = TRUE,
  seqnames.field = "seqnames",
  start.field    = "start",
  end.field      = "end"
)
all_anno <- annotatePeak(all_gr, tssRegion = c(-3000,3000),
                         TxDb = txdb, annoDb = ORG_PKG, verbose = FALSE)
write.csv(as.data.frame(all_anno),
          file.path(OUTPUT_DIR, "tables", "annotated_all_peaks.csv"),
          row.names = FALSE)

# ------------------------------------------------------------------------------
# SECTION 5: FUNCTIONAL ENRICHMENT - clusterProfiler
# ------------------------------------------------------------------------------
# GO and KEGG enrichment of genes nearest to significant DB peaks.
# Gained and lost peaks analysed separately to distinguish biological processes.
# ------------------------------------------------------------------------------
cat("\n=== SECTION 5: FUNCTIONAL ENRICHMENT (clusterProfiler) ===\n")

run_enrichment <- function(anno_subset, label, org_db = orgdb) {
  gene_ids <- unique(anno_subset$geneId)
  gene_ids <- gene_ids[!is.na(gene_ids) & gene_ids != ""]
  cat("  Genes for", label, "enrichment:", length(gene_ids), "\n")

  if (length(gene_ids) < 5) {
    cat("  Too few genes for enrichment - skipping", label, "\n")
    return(NULL)
  }

  # GO Biological Process
  go_res <- enrichGO(
    gene          = gene_ids,
    OrgDb         = org_db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.20,
    readable      = TRUE
  )

  if (!is.null(go_res) && nrow(go_res) > 0) {
    write.csv(as.data.frame(go_res),
              file.path(OUTPUT_DIR, "tables",
                        paste0("GO_BP_", label, ".csv")),
              row.names = FALSE)

    p_dot <- dotplot(go_res, showCategory = 15) +
      ggtitle(paste("GO:BP -", label))
    ggsave(file.path(OUTPUT_DIR, "plots",
                     paste0("GO_BP_dotplot_", label, ".png")),
           p_dot, width = 10, height = 8, dpi = 300)

    p_emap <- emapplot(pairwise_termsim(go_res), showCategory = 20) +
      ggtitle(paste("GO:BP Network -", label))
    ggsave(file.path(OUTPUT_DIR, "plots",
                     paste0("GO_BP_network_", label, ".png")),
           p_emap, width = 10, height = 9, dpi = 300)
  }

  # KEGG pathway enrichment
  kegg_res <- enrichKEGG(
    gene          = gene_ids,
    organism      = "hsa",    # "hsa" human; "mmu" mouse
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05
  )

  if (!is.null(kegg_res) && nrow(kegg_res) > 0) {
    write.csv(as.data.frame(kegg_res),
              file.path(OUTPUT_DIR, "tables",
                        paste0("KEGG_", label, ".csv")),
              row.names = FALSE)

    p_kegg <- dotplot(kegg_res, showCategory = 15) +
      ggtitle(paste("KEGG -", label))
    ggsave(file.path(OUTPUT_DIR, "plots",
                     paste0("KEGG_dotplot_", label, ".png")),
           p_kegg, width = 10, height = 8, dpi = 300)
  }

  return(list(GO = go_res, KEGG = kegg_res))
}

# Separate annotation for gained vs lost peaks
gained_anno <- as.data.frame(all_anno)[
  rownames(as.data.frame(all_anno)) %in% rownames(db_gained), ]
lost_anno   <- as.data.frame(all_anno)[
  rownames(as.data.frame(all_anno)) %in% rownames(db_lost), ]

enrich_gained <- run_enrichment(gained_anno, paste0("gained_", CONDITION_A))
enrich_lost   <- run_enrichment(lost_anno,   paste0("lost_", CONDITION_B))

cat("Functional enrichment complete.\n")

# ------------------------------------------------------------------------------
# SECTION 6: HOMER DE NOVO MOTIF ENRICHMENT
# ------------------------------------------------------------------------------
# HOMER finds overrepresented TF motifs in significant peaks vs background.
# Exports BED files and calls HOMER from R if available.
# ------------------------------------------------------------------------------
cat("\n=== SECTION 6: HOMER MOTIF ANALYSIS ===\n")

# Export significant peaks as BED files for HOMER input
export_bed <- function(df, filename) {
  bed <- data.frame(
    chr   = df$seqnames,
    start = df$start - 1,   # BED is 0-based
    end   = df$end,
    name  = paste0("peak_", seq_len(nrow(df))),
    score = 0,
    strand = "."
  )
  write.table(bed, filename, sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)
}

gained_bed <- file.path(OUTPUT_DIR, "beds",
                         paste0("gained_peaks_", CONDITION_A, ".bed"))
lost_bed   <- file.path(OUTPUT_DIR, "beds",
                         paste0("lost_peaks_", CONDITION_B, ".bed"))
all_bed    <- file.path(OUTPUT_DIR, "beds", "all_significant_peaks.bed")

export_bed(db_gained, gained_bed)
export_bed(db_lost,   lost_bed)
export_bed(db_sig,    all_bed)
cat("BED files exported to", file.path(OUTPUT_DIR, "beds"), "\n")

if (RUN_HOMER && nchar(HOMER_PATH) > 0 && file.exists(HOMER_PATH)) {

  run_homer <- function(peak_bed, label) {
    homer_out <- file.path(OUTPUT_DIR, "motifs", label)
    dir.create(homer_out, showWarnings = FALSE)
    cmd <- paste(
      HOMER_PATH,
      peak_bed,
      HOMER_GENOME,
      homer_out,
      "-size given",
      "-mask",
      "-p", 4
    )
    cat("  Running HOMER for:", label, "\n")
    system(cmd)
    cat("  HOMER complete:", homer_out, "\n")
  }

  if (nrow(db_gained) >= 10) run_homer(gained_bed, paste0("gained_", CONDITION_A))
  if (nrow(db_lost)   >= 10) run_homer(lost_bed,   paste0("lost_",   CONDITION_B))

} else {
  cat("HOMER not available or RUN_HOMER = FALSE.\n")
  cat("To run manually:\n")
  cat("  findMotifsGenome.pl", all_bed, HOMER_GENOME,
      file.path(OUTPUT_DIR, "motifs/all_significant"),
      "-size given -mask\n")
}

# ------------------------------------------------------------------------------
# SECTION 7: SUMMARY TABLE
# ------------------------------------------------------------------------------
cat("\n=== SECTION 7: SUMMARY ===\n")

summary_df <- data.frame(
  Metric = c(
    "Total peaks tested",
    paste("Significant (FDR <", FDR_CUTOFF, ", |FC| >", FC_CUTOFF, ")"),
    paste("Gained in", CONDITION_A),
    paste("Lost in",   CONDITION_B),
    "Annotated to genes",
    "GO:BP terms significant (gained)",
    "GO:BP terms significant (lost)"
  ),
  Value = c(
    nrow(db_df),
    nrow(db_sig),
    nrow(db_gained),
    nrow(db_lost),
    nrow(anno_df),
    ifelse(!is.null(enrich_gained$GO), nrow(enrich_gained$GO), 0),
    ifelse(!is.null(enrich_lost$GO),   nrow(enrich_lost$GO),   0)
  )
)

write.csv(summary_df,
          file.path(OUTPUT_DIR, "tables", "analysis_summary.csv"),
          row.names = FALSE)
cat("\nAnalysis Summary:\n"); print(summary_df)

cat("\n=== PIPELINE COMPLETE ===\n")
cat("All outputs in:", OUTPUT_DIR, "\n")
