###############################################################################
# 01_RNAseq_DESeq2.R
#
# RNA-seq differential expression analysis for the Lowe-syndrome multi-omics
# manuscript (5 LS patients vs. 5 healthy controls).
#
# Upstream (not in this script):
#   Raw FASTQ -> fastp v0.23.4 (Q>=20, N<10%, length>=20, adapter trim)
#   Cleaned reads -> HISAT2 v2.2.1 alignment to GRCh38 (Ensembl r109)
#   Quantification -> RSEM v1.3.3 with GENCODE v43 annotation, gene-level TPM
#
# Inputs:
#   counts_matrix.csv     gene x sample integer count matrix from RSEM
#   sample_metadata.csv   columns: sample_id, group (LS|HC)
#
# Outputs:
#   DESeq2_DE_results.csv   per-gene log2FC, lfcSE, stat, P, P_adj
#
# Versions referenced in manuscript: R 4.3.0, DESeq2 1.40.0
###############################################################################

suppressPackageStartupMessages({
  library(DESeq2)
})

# ---------- 1. Load inputs ----------
counts <- read.csv("counts_matrix.csv", row.names = 1, check.names = FALSE)
meta   <- read.csv("sample_metadata.csv", stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_id
stopifnot(all(colnames(counts) == meta$sample_id))

meta$group <- factor(meta$group, levels = c("HC", "LS"))   # HC as reference

# ---------- 2. Construct DESeq2 dataset ----------
dds <- DESeqDataSetFromMatrix(countData = round(counts),
                              colData   = meta,
                              design    = ~ group)

# Pre-filter: mean count >= 10 across all samples (per Methods)
keep <- rowMeans(counts(dds)) >= 10
dds  <- dds[keep, ]

# ---------- 3. Run DESeq2 ----------
dds <- DESeq(dds)
res <- results(dds, contrast = c("group", "LS", "HC"),
               independentFiltering = TRUE, alpha = 0.05)

# ---------- 4. Format and export ----------
out <- as.data.frame(res)
out$gene_id <- rownames(out)
out <- out[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE",
               "stat", "pvalue", "padj")]
names(out) <- c("gene_id", "baseMean", "Log2FC", "lfcSE",
                "Wald_stat", "Pvalue", "Padjust")

# Per Methods: DEGs defined as |log2FC| > 1 and P_adj < 0.05
out$Significant <- !is.na(out$Padjust) &
                   out$Padjust < 0.05 &
                   abs(out$Log2FC) > 1
out$Regulate <- ifelse(is.na(out$Log2FC), NA,
                ifelse(out$Log2FC > 0, "Up",
                ifelse(out$Log2FC < 0, "Down", NA)))

write.csv(out, "DESeq2_DE_results.csv", row.names = FALSE)

cat(sprintf("Total genes after pre-filter: %d\n",     nrow(out)))
cat(sprintf("DEGs (|log2FC|>1, P_adj<0.05):  %d\n",   sum(out$Significant, na.rm = TRUE)))
cat(sprintf("  Up:    %d\n",
            sum(out$Significant & out$Regulate == "Up",   na.rm = TRUE)))
cat(sprintf("  Down:  %d\n",
            sum(out$Significant & out$Regulate == "Down", na.rm = TRUE)))
