
# ============================================================
# METATRANSCRIPTOMICS DIFFERENTIAL EXPRESSION ANALYSIS
# DESeq2: Treated vs Control
# Salmon + tximport + DESeq2
# Feature/transcript-level analysis
# ============================================================

# ============================================================
# 1. Load libraries
# ============================================================

library(tximport)
library(DESeq2)
library(ggplot2)
library(pheatmap)

# ============================================================
# 2. Define samples
# ============================================================

sample_names <- c(
  "SRR37808534",
  "SRR37808535",
  "SRR37808538",
  "SRR37808539"
)

# ============================================================
# 3. Define Salmon quant.sf files
# ============================================================

base_dir <- "/home/CommonFolderToShare/metatranscriptomics"

files <- file.path(
  base_dir,
  paste0(sample_names, "_salmon_quant"),
  "quant.sf"
)

names(files) <- sample_names

# Check that all files exist
if (!all(file.exists(files))) {
  print(files[!file.exists(files)])
  stop("One or more Salmon quant.sf files were not found.")
}

print("Salmon files:")
print(files)

# ============================================================
# 4. Load metadata
# ============================================================

sample_info <- read.csv(
  file.path("metadata_c.csv"),
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

sample_info$sample <- trimws(sample_info$sample)
sample_info$condition <- trimws(sample_info$condition)

# Set sample names as row names
rownames(sample_info) <- sample_info$sample

# Control is the reference
sample_info$condition <- factor(
  sample_info$condition,
  levels = c("Control", "Treated")
)

print("Metadata:")
print(sample_info)

# ============================================================
# 5. Check sample names
# ============================================================

if (!all(sample_names %in% rownames(sample_info))) {
  stop("Some samples are missing from metadata.")
}

# Reorder metadata to match Salmon files
sample_info <- sample_info[sample_names, , drop = FALSE]

print("Metadata after matching:")
print(sample_info)

if (!all(rownames(sample_info) == sample_names)) {
  stop("Metadata and count samples are not in the same order.")
}

# ============================================================
# 6. Import Salmon results with tximport
# ============================================================

txi <- tximport(
  files,
  type = "salmon",
  txOut = TRUE
)

print("tximport completed.")

print("Dimensions of imported counts:")
print(dim(txi$counts))

print("First few feature IDs:")
print(head(rownames(txi$counts)))

# ============================================================
# 7. Create DESeq2 dataset
# ============================================================

dds <- DESeqDataSetFromTximport(
  txi = txi,
  colData = sample_info,
  design = ~ condition
)

print(dds)

# ============================================================
# 8. Filter low-abundance features
# ============================================================

# Keep features having at least 10 estimated counts
# in at least 2 samples

keep <- rowSums(counts(dds) >= 10) >= 2

dds <- dds[keep, ]

print("Number of features after filtering:")
print(nrow(dds))

# ============================================================
# 9. Run DESeq2
# ============================================================

dds <- DESeq(dds)

# ============================================================
# 10. Treated vs Control
# ============================================================

res <- results(
  dds,
  contrast = c("condition", "Treated", "Control")
)

# Order by adjusted p-value
res <- res[order(res$padj, na.last = NA), ]

res_df <- as.data.frame(res)

# Add feature IDs
res_df$feature <- rownames(res_df)

# Save complete results
write.csv(
  res_df,
  file.path(
    "DESeq2_results_Treated_vs_Control.csv"
  ),
  row.names = FALSE
)

print("Top DESeq2 results:")
print(head(res_df, 20))

# ============================================================
# 11. Significant features
# ============================================================

significant_DEGs <- res_df[
  !is.na(res_df$padj) &
  res_df$padj < 0.05 &
  abs(res_df$log2FoldChange) > 1,
]

write.csv(
  significant_DEGs,
  file.path("Significant_DEGs.csv"),
  row.names = FALSE
)

# ============================================================
# 12. Upregulated features
# ============================================================

upregulated <- res_df[
  !is.na(res_df$padj) &
  res_df$padj < 0.05 &
  res_df$log2FoldChange > 1,
]

write.csv(
  upregulated,
  file.path("Upregulated_features.csv"),
  row.names = FALSE
)

# ============================================================
# 13. Downregulated features
# ============================================================

downregulated <- res_df[
  !is.na(res_df$padj) &
  res_df$padj < 0.05 &
  res_df$log2FoldChange < -1,
]

write.csv(
  downregulated,
  file.path("Downregulated_features.csv"),
  row.names = FALSE
)

print("Number of significant features:")
print(nrow(significant_DEGs))

print("Number upregulated:")
print(nrow(upregulated))

print("Number downregulated:")
print(nrow(downregulated))

# ============================================================
# 14. rlog transformation
# ============================================================

rld <- rlog(
  dds,
  blind = TRUE
)

# ============================================================
# 15. PCA
# ============================================================

pcaData <- plotPCA(
  rld,
  intgroup = "condition",
  returnData = TRUE
)

percentVar <- round(
  100 * attr(pcaData, "percentVar")
)

pdf(
  file.path("PCA_plot.pdf"),
  width = 7,
  height = 6
)

print(
  ggplot(
    pcaData,
    aes(
      x = PC1,
      y = PC2,
      color = condition,
      label = name
    )
  ) +
    geom_point(size = 4) +
    geom_text(
      vjust = -1,
      size = 3
    ) +
    xlab(
      paste0(
        "PC1: ",
        percentVar[1],
        "% variance"
      )
    ) +
    ylab(
      paste0(
        "PC2: ",
        percentVar[2],
        "% variance"
      )
    ) +
    theme_minimal(base_size = 14) +
    labs(
      title = "PCA of Metatranscriptomic Samples",
      color = "Condition"
    )
)

dev.off()

# ============================================================
# 16. Volcano plot
# ============================================================

volcano_df <- res_df[
  !is.na(res_df$padj),
]

volcano_df$significance <- "Not Significant"

volcano_df$significance[
  volcano_df$padj < 0.05 &
  volcano_df$log2FoldChange > 1
] <- "Upregulated"

volcano_df$significance[
  volcano_df$padj < 0.05 &
  volcano_df$log2FoldChange < -1
] <- "Downregulated"

pdf(
  file.path("Volcano_plot.pdf"),
  width = 8,
  height = 6
)

print(
  ggplot(
    volcano_df,
    aes(
      x = log2FoldChange,
      y = -log10(padj),
      color = significance
    )
  ) +
    geom_point(
      alpha = 0.7,
      size = 1.5
    ) +
    scale_color_manual(
      values = c(
        "Upregulated" = "red",
        "Downregulated" = "blue",
        "Not Significant" = "grey"
      )
    ) +
    geom_vline(
      xintercept = c(-1, 1),
      linetype = "dashed"
    ) +
    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed"
    ) +
    theme_minimal(base_size = 14) +
    labs(
      title = "Volcano Plot: Treated vs Control",
      x = "Log2 Fold Change",
      y = "-Log10 Adjusted P-value"
    )
)

dev.off()

# ============================================================
# 17. Heatmap of top 50 DE features
# ============================================================

res_ordered <- res[
  order(res$padj, na.last = NA),
]

topGenes <- head(
  rownames(res_ordered),
  min(50, nrow(res_ordered))
)

print("Top features:")
print(topGenes)

if (length(topGenes) > 1) {

  mat <- assay(rld)[
    topGenes,
    ,
    drop = FALSE
  ]

  # Z-score by feature
  mat <- t(
    scale(
      t(mat)
    )
  )

  annotation_col <- data.frame(
    condition = sample_info$condition
  )

  rownames(annotation_col) <- rownames(sample_info)

  pdf(
    file.path(
      "Heatmap_Top50_DE_features.pdf"
    ),
    width = 8,
    height = 10
  )

  pheatmap(
    mat,
    annotation_col = annotation_col,
    show_rownames = TRUE,
    fontsize_row = 6,
    main = "Top Differentially Expressed Features"
  )

  dev.off()
}

# ============================================================
# 18. Save normalized counts
# ============================================================

normalized_counts <- counts(
  dds,
  normalized = TRUE
)

write.csv(
  as.data.frame(normalized_counts),
  file.path(
    "DESeq2_normalized_counts.csv"
  )
)

# ============================================================
# 19. Analysis summary
# ============================================================

cat("\n============================================\n")
cat("DESeq2 ANALYSIS COMPLETE\n")
cat("============================================\n")

cat("Samples:", ncol(dds), "\n")
cat("Features after filtering:", nrow(dds), "\n")
cat("Significant features:", nrow(significant_DEGs), "\n")
cat("Upregulated:", nrow(upregulated), "\n")
cat("Downregulated:", nrow(downregulated), "\n")

cat("\nComparison:\n")
cat("Treated vs Control\n")

cat("\n============================================\n")

