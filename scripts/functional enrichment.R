# ==============================================================================
#  Post-DESeq2 Functional Annotation & KEGG Pathway Enrichment
# Study:   BioProject PRJNA1293448 (Mmu vs Pco+Mmu on Aos at 72 h)
# Input:   DESeq2_results_Treated_vs_Control.csv + eggNOG-mapper 
# ==============================================================================

library(tidyverse)
library(readxl)
library(clusterProfiler)
library(pheatmap)

# Set working directory
setwd("D:/metatranscriptomics")

# ------------------------------------------------------------------------------
# 1. Load Existing DESeq2 Results
# ------------------------------------------------------------------------------
deseq_res <- read.csv("DESeq2_results_Treated_vs_Control.csv", stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 2. Load eggNOG-mapper v3 Excel File & Auto-Detect Header Row
# ------------------------------------------------------------------------------
raw_eggnog <- read_excel(file.choose(), col_names = FALSE)

# Search for '#query' or 'query' in Col 1, or 'seed_ortholog' in Col 2
header_row <- which(trimws(as.character(raw_eggnog[[1]])) %in% c("#query", "query"))[1]
if (is.na(header_row)) {
  header_row <- which(trimws(as.character(raw_eggnog[[2]])) == "seed_ortholog")[1]
}
stopifnot(!is.na(header_row))

# Extract data rows and assign clean column names
eggnog <- raw_eggnog[(header_row + 1):nrow(raw_eggnog), ]
colnames(eggnog) <- trimws(as.character(unlist(raw_eggnog[header_row, ])))
colnames(eggnog)[1] <- "feature"

# Remove any stray comment/header rows
eggnog <- eggnog %>%
  filter(!is.na(feature) & !grepl("^#", feature))

# ------------------------------------------------------------------------------
# 3. Merge DESeq2 Results with eggNOG Functional Annotations
# ------------------------------------------------------------------------------
annotated_degs <- deseq_res %>%
  left_join(eggnog, by = "feature")

write.csv(annotated_degs, "DESeq2_annotated_full.csv", row.names = FALSE)

# Filter for statistically significant DEGs (padj < 0.05 & |log2FC| > 1)
sig_degs <- annotated_degs %>%
  filter(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1) %>%
  mutate(regulation = ifelse(log2FoldChange > 0, "Upregulated (Pco+Mmu)", "Downregulated (Pco+Mmu)"))

write.csv(sig_degs, "DESeq2_significant_annotated.csv", row.names = FALSE)

cat("Total features in DESeq2 results:", nrow(deseq_res), "\n")

cat("Annotated features matched:", sum(!is.na(annotated_degs$seed_ortholog)), "\n")
cat("Significant DEGs (padj < 0.05 & |log2FC| > 1):", nrow(sig_degs), "\n")

# ------------------------------------------------------------------------------
# 4. Extract Clean KEGG Orthology (KO) IDs (emapper v3 format: "K02970")
# ------------------------------------------------------------------------------
get_ko_list <- function(df) {
  df %>%
    filter(!is.na(KEGG_ko) & KEGG_ko != "-") %>%
    separate_rows(KEGG_ko, sep = ",") %>%
    mutate(KEGG_ko = trimws(KEGG_ko)) %>%
    filter(grepl("^K[0-9]{5}$", KEGG_ko)) %>%
    pull(KEGG_ko) %>%
    unique()
}

universe_ko <- get_ko_list(annotated_degs)
up_ko       <- sig_degs %>% filter(log2FoldChange >  1) %>% get_ko_list()
down_ko     <- sig_degs %>% filter(log2FoldChange < -1) %>% get_ko_list()

cat("Unique KOs -> Universe:", length(universe_ko), "| Up:", length(up_ko), "| Down:", length(down_ko), "\n")

# ------------------------------------------------------------------------------
# 5. Run KEGG Pathway Enrichment (clusterProfiler)
# ------------------------------------------------------------------------------
kegg_up <- enrichKEGG(
  gene          = up_ko,
  universe      = universe_ko,
  organism      = "ko",
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH"
)

kegg_down <- enrichKEGG(
  gene          = down_ko,
  universe      = universe_ko,
  organism      = "ko",
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH"
)

if (!is.null(kegg_up) && nrow(as.data.frame(kegg_up)) > 0) {
  write.csv(as.data.frame(kegg_up), "KEGG_enrichment_upregulated.csv", row.names = FALSE)
  p_up <- dotplot(kegg_up, showCategory = 15) +
    ggtitle("Enriched KEGG Pathways: Upregulated in Pco+Mmu") +
    theme_bw()
  ggsave("KEGG_Dotplot_Upregulated.pdf", p_up, width = 8, height = 6)
  cat("Saved KEGG_enrichment_upregulated.csv and dotplot!\n")
} else {
  cat("No significantly enriched KEGG pathways for upregulated genes at padj < 0.05.\n")
}

if (!is.null(kegg_down) && nrow(as.data.frame(kegg_down)) > 0) {
  write.csv(as.data.frame(kegg_down), "KEGG_enrichment_downregulated.csv", row.names = FALSE)
  p_down <- dotplot(kegg_down, showCategory = 15) +
    ggtitle("Enriched KEGG Pathways: Downregulated in Pco+Mmu") +
    theme_bw()
  ggsave("KEGG_Dotplot_Downregulated.pdf", p_down, width = 8, height = 6)
  cat("Saved KEGG_enrichment_downregulated.csv and dotplot!\n")
} else {
  cat("No significantly enriched KEGG pathways for downregulated genes at padj < 0.05.\n")
}

# ------------------------------------------------------------------------------
# 6. Summary Barplot of COG Functional Categories in Significant DEGs
# ------------------------------------------------------------------------------
# Map official single-letter COG functional descriptions
cog_labels <- c(
  "C" = "C: Energy production & conversion",
  "G" = "G: Carbohydrate transport & metabolism",
  "E" = "E: Amino acid transport & metabolism",
  "F" = "F: Nucleotide transport & metabolism",
  "H" = "H: Coenzyme transport & metabolism",
  "I" = "I: Lipid transport & metabolism",
  "J" = "J: Translation & ribosomal biogenesis",
  "K" = "K: Transcription",
  "L" = "L: Replication, recombination & repair",
  "M" = "M: Cell wall/membrane biogenesis",
  "N" = "N: Cell motility",
  "O" = "O: Post-translational modification & chaperones",
  "P" = "P: Inorganic ion transport & metabolism",
  "Q" = "Q: Secondary metabolites biosynthesis",
  "T" = "T: Signal transduction mechanisms",
  "U" = "U: Intracellular trafficking & secretion",
  "V" = "V: Defense mechanisms",
  "S" = "S: Function unknown"
)

cog_summary_clean <- sig_degs %>%
  filter(!is.na(COG_category) & COG_category != "-") %>%
  # Remove 'COGxxxx' IDs so only single-letter functional codes remain
  mutate(COG_clean = gsub("COG[0-9]+", "", COG_category)) %>%
  separate_rows(COG_clean, sep = "") %>%
  filter(COG_clean %in% names(cog_labels)) %>%
  mutate(COG_desc = cog_labels[COG_clean]) %>%
  count(regulation, COG_desc)

p_cog_clean <- ggplot(cog_summary_clean, aes(x = reorder(COG_desc, n), y = n, fill = regulation)) +
  geom_col(position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("Upregulated (Pco+Mmu)" = "#D95F02",
                               "Downregulated (Pco+Mmu)" = "#1B9E77")) +
  labs(title = "COG Functional Categories of Significant DEGs",
       x = NULL,
       y = "Number of Differentially Expressed Features",
       fill = "Direction") +
  theme_bw()

ggsave("COG_Category_DEGs_Barplot.pdf", p_cog_clean, width = 10, height = 5)


# Generate Top 25 Annotated DEGs Barplot
top_named_degs <- sig_degs %>%
  mutate(
    clean_pfam = sub("_.*", "", PFAMs),
    gene_label = case_when(
      !is.na(Preferred_name) & Preferred_name != "-" ~ paste0(Preferred_name, " (", feature, ")"),
      !is.na(clean_pfam) & clean_pfam != "-"         ~ paste0(clean_pfam, " [PFAM] (", feature, ")"),
      TRUE                                           ~ NA_character_
    )
  ) %>%
  filter(!is.na(gene_label)) %>%
  arrange(padj) %>%
  slice_head(n = 25)

p_top_genes <- ggplot(top_named_degs,
                      aes(x = reorder(gene_label, log2FoldChange),
                          y = log2FoldChange,
                          fill = regulation)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("Upregulated (Pco+Mmu)"   = "#D95F02",
                               "Downregulated (Pco+Mmu)" = "#1B9E77")) +
  labs(title    = "Top 25 Annotated Differentially Expressed Features",
       subtitle = "Pco+Mmu vs Mmu on Alginate Oligosaccharides (72 h)",
       x        = NULL,
       y        = "Log2 Fold Change",
       fill     = "Regulation") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 8))

ggsave("Top25_Annotated_DEGs_Barplot.pdf", p_top_genes, width = 10, height = 7)

# 1. Select Top 30 Significant DEGs with clean, short gene names only
top_heatmap_degs <- sig_degs %>%
  filter(feature %in% rownames(log_counts)) %>%
  mutate(
    clean_pfam = sub("_.*", "", PFAMs),
    gene_name = case_when(
      !is.na(Preferred_name) & Preferred_name != "-" ~ Preferred_name,
      !is.na(clean_pfam) & clean_pfam != "-"         ~ paste0(clean_pfam, " [PFAM]"),
      TRUE                                           ~ paste0("Uncharacterized (", sub(".*__", "", feature), ")")
    )
  ) %>%
  arrange(padj) %>%
  slice_head(n = 30) %>%
  # Make duplicate gene names across contigs unique (e.g., dosC_1, dosC_1.1)
  mutate(gene_name_unique = make.unique(gene_name))

# 2. Subset matrix and apply Z-score row scaling
mat <- as.matrix(log_counts[top_heatmap_degs$feature, ])
rownames(mat) <- top_heatmap_degs$gene_name_unique
mat_scaled <- t(scale(t(mat)))

# 3. Plot and save clean Heatmap (width = 9.5 prevents title clipping)
pdf("Heatmap_Top30_Annotated_DEGs.pdf", width = 9.5, height = 8.5)
pheatmap(
  mat_scaled,
  annotation_col    = sample_annotation,
  annotation_colors = annotation_colors,
  cluster_rows      = TRUE,
  cluster_cols      = TRUE,
  show_rownames     = TRUE,
  fontsize_row      = 9,
  fontsize_col      = 10,
  border_color      = NA,
  main              = "Top 30 Differentially Expressed Genes (Z-score)"
)
dev.off()
