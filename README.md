# ChIP-Seq / CUT&RUN Epigenomics Pipeline

End-to-end ChIP-seq and CUT&RUN analysis pipeline from raw FASTQ reads to
differential binding, functional enrichment, and de novo motif discovery.
Implements ENCODE-standard upstream processing and DiffBind/DESeq2-based
differential analysis with ChIPseeker annotation and HOMER motif enrichment.

Designed to identify condition-specific changes in transcription factor
occupancy or histone modification landscapes, resolve genomic features
driving differential binding, and discover enriched regulatory motifs
underlying observed chromatin state differences.

This repository is a reproducible, dataset-agnostic pipeline template with
methodology validated against ENCODE standards and published best practices.

## Repository Structure

```
├── 01_chipseq_upstream.sh       # QC, alignment, deduplication, peak calling
├── 02_differential_binding.R    # Differential binding, annotation, enrichment
└── README.md
```

## Pipeline Overview

### Upstream (Shell)
| Step | Tool | Purpose |
|------|------|---------|
| Raw QC | FastQC | Read quality assessment |
| Trimming | Trim Galore | Adapter removal + quality filtering |
| Alignment | Bowtie2 | Reference genome alignment (MAPQ ≥ 30) |
| Filtering | SAMtools + BEDtools | Blacklist removal, sort, index |
| Deduplication | Picard MarkDuplicates | PCR duplicate removal |
| BigWig tracks | deepTools bamCoverage | RPKM-normalized coverage tracks |
| Peak calling | MACS2 | Peaks with matched input/IgG control |
| QC metric | FRiP score | Fraction of reads in peaks |

### Downstream (R)
| Step | Tool | Purpose |
|------|------|---------|
| Consensus peaks | DiffBind | Multi-sample reproducible peak set |
| Differential binding | DiffBind + DESeq2 | Condition-wise DB analysis |
| Visualization | ggplot2, pheatmap | Volcano, MA, heatmap plots |
| Peak annotation | ChIPseeker | Genomic feature + TSS distance |
| Functional enrichment | clusterProfiler | GO:BP + KEGG pathway analysis |
| Motif enrichment | HOMER | De novo + known TF motif discovery |

### Key Design Choices

**DESeq2 within DiffBind**
DESeq2 models ChIP-seq peak counts as negative binomial, handles overdispersion,
and applies library-size normalization internally. Recommended over edgeR for
ChIP-seq differential binding per ENCODE standards and DiffBind documentation.

**Input/IgG control**
Matched input or IgG control BAM is required for MACS2 peak calling. Without
a control, false discovery rates are inflated. The pipeline supports
control-free calling with a warning, but control use is strongly recommended.

**FRiP score interpretation**
- FRiP ≥ 0.01 - ENCODE minimum threshold
- FRiP ≥ 0.05 - acceptable for histone marks
- FRiP ≥ 0.20 - good quality for TF ChIP-seq
- FRiP ≥ 0.30 - typical for CUT&RUN (lower background)

**Separate enrichment for gained vs lost peaks**
Gained and lost DB peaks are enriched separately to distinguish biological
processes active in each condition - pooling them would obscure directionality.

**HOMER for de novo motifs**
HOMER finds overrepresented sequence motifs relative to a matched GC-content
background - critical for identifying TF binding sites driving the observed
chromatin differences.

**Note on CUT&RUN-specific parameters**
This pipeline is primarily optimised for standard ChIP-seq. CUT&RUN data
with small-fragment enrichment (< 120 bp) may benefit from MACS2 called
with `--nomodel --extsize 200` to better capture nucleosome-free regions.
Adjust `MACS2_FORMAT` and peak calling parameters in `01_chipseq_upstream.sh`
accordingly for CUT&RUN applications.

## Requirements

**Upstream (system tools):**
```bash
conda install -c bioconda fastqc trim-galore bowtie2 samtools \
  picard deeptools macs2 bedtools
```

**Downstream (R):**
```r
# Bioconductor
BiocManager::install(c(
  "DiffBind", "DESeq2", "ChIPseeker",
  "clusterProfiler", "enrichplot",
  "TxDb.Hsapiens.UCSC.hg38.knownGene",   # or matching genome
  "org.Hs.eg.db",
  "GenomicRanges", "GenomeInfoDb", "AnnotationDbi"
))

# CRAN
install.packages(c("ggplot2", "patchwork", "dplyr",
                   "pheatmap", "ggrepel", "RColorBrewer"))
```

**HOMER (for motif analysis):**
```bash
# http://homer.ucsd.edu/homer/introduction/install.html
perl /path/to/configureHomer.pl -install hg38
```

## Usage

**Step 1 - Configure and run upstream pipeline**

Edit the `CONFIGURATION` block at the top of `01_chipseq_upstream.sh`:
```bash
GENOME_INDEX="path/to/bowtie2/hg38"
BLACKLIST_BED="path/to/hg38-blacklist.v2.bed"
SAMPLES=(
  "CHIP_SAMPLE_1:sample1_R1.fastq.gz:sample1_R2.fastq.gz:input.bam"
  "CHIP_SAMPLE_2:sample2_R1.fastq.gz:sample2_R2.fastq.gz:input.bam"
)
```
Then run:
```bash
bash 01_chipseq_upstream.sh
```

**Step 2 - Prepare sample sheet**

Create `chipseq_sample_sheet.csv`:
```
SampleID,Condition,Replicate,bamReads,Peaks,bamControl
ChIP_Cond1_Rep1,Condition1,1,bam/sample1_dedup.bam,peaks/sample1_peaks.narrowPeak,bam/input.bam
ChIP_Cond2_Rep1,Condition2,1,bam/sample2_dedup.bam,peaks/sample2_peaks.narrowPeak,bam/input.bam
```

**Step 3 - Run differential binding analysis**

Edit `SECTION 0` in `02_differential_binding.R`:
```r
CONDITION_A <- "Condition1"
CONDITION_B <- "Condition2"
```
Then run:
```r
source("02_differential_binding.R")
```

## Input Requirements

```
# Per sample:
*_dedup.bam          # deduplicated, blacklist-filtered BAM
*_dedup.bam.bai      # BAM index
*_peaks.narrowPeak   # MACS2 peak file
input_control.bam    # matched input/IgG BAM (strongly recommended)
```

## Output Structure

```
chipseq_outputs/           # upstream outputs (from script 1)
├── bam_final/             - deduplicated BAMs
├── bigwigs/               - RPKM-normalized bigWig tracks
├── peaks/                 - MACS2 peak files
└── qc_summary/            - flagstat, FRiP, bowtie2 logs

diffbind_outputs/          # downstream outputs (from script 2)
├── plots/
│   ├── sample_correlation_heatmap.png
│   ├── sample_pca.png
│   ├── volcano_plot.png
│   ├── ma_plot.png
│   ├── significant_peaks_heatmap.png
│   ├── peak_feature_distribution.png
│   ├── tss_distance_distribution.png
│   ├── GO_BP_dotplot_*.png
│   └── KEGG_dotplot_*.png
├── tables/
│   ├── diffbind_all_peaks.csv
│   ├── diffbind_significant.csv
│   ├── annotated_significant_peaks.csv
│   ├── annotated_all_peaks.csv
│   ├── GO_BP_gained_*.csv
│   ├── GO_BP_lost_*.csv
│   ├── KEGG_gained_*.csv
│   └── analysis_summary.csv
├── beds/                  - BED files for HOMER input
├── motifs/                - HOMER motif output directories
└── dba_object.rds
```

## References

- Ross-Innes et al. 2012 - DiffBind (Nature)
- Love et al. 2014 - DESeq2 (Genome Biology)
- Zhang et al. 2008 - MACS2 (Genome Biology)
- Yu et al. 2015 - ChIPseeker (Bioinformatics)
- Yu et al. 2012 - clusterProfiler (OMICS)
- Heinz et al. 2010 - HOMER (Molecular Cell)
- Langmead & Salzberg 2012 - Bowtie2 (Nature Methods)
- Ramírez et al. 2016 - deepTools2 (Nucleic Acids Research)
- Landt et al. 2012 - ENCODE ChIP-seq guidelines (Genome Research)

## Disclaimer

This repository contains reusable analysis code only. It is designed as a
reproducible, dataset-agnostic template applicable to any ChIP-seq or
CUT&RUN dataset via user-supplied parameters.

Dataset-specific findings, result files, and analyses conducted as part of
ongoing or confidential research are not included and remain separate from
this codebase. Parameters require calibration based on the target protein,
cell type, and sequencing depth.

Shared for portfolio and demonstration purposes only. No license is granted
for reuse, modification, or redistribution - please reach out if any discussion
or collaboration.
