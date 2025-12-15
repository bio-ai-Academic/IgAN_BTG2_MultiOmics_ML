#!/usr/bin/env Rscript
# 03_DEG_limma_plots.R
# Purpose: limma DEG analysis + Volcano + Heatmap (training cohort)
# Input: Step02 training cohort outputs (ComBat corrected expression + design table)
# Output: DEG tables + plots

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(limma)
  library(ggplot2)
  library(pheatmap)
})

# -------------------------------
# Args
# -------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx == length(args)) return(default)
  args[idx + 1]
}

INDIR <- get_arg("--indir", "results_step02")
OUTDIR <- get_arg("--outdir", "results_step03")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# Default inputs from step02
expr_file <- get_arg("--expr", file.path(INDIR, "train", "train_merged_quantile_combat.tsv"))
design_file <- get_arg("--design", file.path(INDIR, "train", "train_design.tsv"))

# Thresholds (as manuscript)
LOGFC_CUTOFF <- as.numeric(get_arg("--logfc", "1"))
FDR_CUTOFF <- as.numeric(get_arg("--fdr", "0.05"))

# -------------------------------
# Load data
# -------------------------------
if (!file.exists(expr_file)) stop("Missing expression file: ", expr_file)
if (!file.exists(design_file)) stop("Missing design file: ", design_file)

expr_df <- readr::read_tsv(expr_file, show_col_types = FALSE)
if (!"gene_symbol" %in% colnames(expr_df)) stop("Expression file must contain 'gene_symbol' column.")
expr_mat <- expr_df %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  column_to_rownames("gene_symbol") %>%
  as.matrix()
storage.mode(expr_mat) <- "double"

design_df <- readr::read_tsv(design_file, show_col_types = FALSE)
stopifnot(all(c("sample_id", "group") %in% colnames(design_df)))

# Align samples
samples <- design_df$sample_id
missing <- setdiff(samples, colnames(expr_mat))
if (length(missing) > 0) stop("Samples missing in expression matrix: ", paste(missing, collapse = ", "))

expr_mat <- expr_mat[, samples, drop = FALSE]

# Group factor with explicit level order: Control vs IgAN
group <- factor(design_df$group, levels = c("Control", "IgAN"))
if (any(is.na(group))) stop("Group contains NA. Check design file group labels.")

# -------------------------------
# limma DEG
# -------------------------------
# Design matrix with no intercept, then define contrast IgAN-Control
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

fit <- limma::lmFit(expr_mat, design)
cont <- limma::makeContrasts(IgAN_vs_Control = IgAN - Control, levels = design)
fit2 <- limma::contrasts.fit(fit, cont)
fit2 <- limma::eBayes(fit2)

deg <- limma::topTable(fit2, coef = "IgAN_vs_Control", number = Inf, sort.by = "P") %>%
  rownames_to_column("gene_symbol") %>%
  as_tibble()

# Add explicit columns used in manuscript logic
deg <- deg %>%
  mutate(
    log2FC = logFC,
    FDR = adj.P.Val,
    neglog10P = -log10(P.Value),
    direction = case_when(
      FDR < FDR_CUTOFF & log2FC >  LOGFC_CUTOFF ~ "Up",
      FDR < FDR_CUTOFF & log2FC < -LOGFC_CUTOFF ~ "Down",
      TRUE ~ "NotSig"
    )
  )

# Save full table
write_tsv(deg, file.path(OUTDIR, "DEG_table_all.tsv"))

# Significant DEGs
deg_sig <- deg %>%
  filter(FDR < FDR_CUTOFF, abs(log2FC) > LOGFC_CUTOFF) %>%
  arrange(FDR, desc(abs(log2FC)))
write_tsv(deg_sig, file.path(OUTDIR, "DEG_significant.tsv"))

# Summary counts
summary_counts <- deg %>%
  count(direction) %>%
  arrange(match(direction, c("Up", "Down", "NotSig")))
write_tsv(summary_counts, file.path(OUTDIR, "DEG_summary_counts.tsv"))

message("DEG done. Significant genes: ", nrow(deg_sig))
message("Up: ", sum(deg$direction == "Up"), " | Down: ", sum(deg$direction == "Down"))

# -------------------------------
# Volcano plot
# -------------------------------
vol <- ggplot(deg, aes(x = log2FC, y = neglog10P)) +
  geom_point(aes(alpha = direction), size = 1.2) +
  geom_vline(xintercept = c(-LOGFC_CUTOFF, LOGFC_CUTOFF), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(
    title = "Volcano plot (IgAN vs Control)",
    x = "log2 fold change (IgAN - Control)",
    y = "-log10(P-value)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "none"
  )

# Improve visibility: set alpha by class (without manual colors)
vol <- vol + scale_alpha_manual(values = c(Up = 0.9, Down = 0.9, NotSig = 0.35), drop = FALSE)

ggsave(file.path(OUTDIR, "Volcano_IgAN_vs_Control.pdf"), plot = vol, width = 7, height = 5.5)
ggsave(file.path(OUTDIR, "Volcano_IgAN_vs_Control.png"), plot = vol, width = 7, height = 5.5, dpi = 300)

# -------------------------------
# Heatmap for significant DEGs
# -------------------------------
# Use top N significant genes (default 50), but keep all if fewer
TOP_N <- 50
top_genes <- deg_sig %>% slice_head(n = TOP_N) %>% pull(gene_symbol)

if (length(top_genes) >= 2) {
  mat_hm <- expr_mat[top_genes, , drop = FALSE]

  # Row-scale (z-score) for visualization
  mat_scaled <- t(scale(t(mat_hm)))
  mat_scaled[is.na(mat_scaled)] <- 0

  # Annotation
  ann_col <- tibble(sample_id = design_df$sample_id, group = group) %>%
    column_to_rownames("sample_id")

  # Save the matrix used for heatmap
  write_tsv(as.data.frame(mat_hm) %>% rownames_to_column("gene_symbol"),
            file.path(OUTDIR, "Heatmap_matrix_topDEGs_raw.tsv"))
  write_tsv(as.data.frame(mat_scaled) %>% rownames_to_column("gene_symbol"),
            file.path(OUTDIR, "Heatmap_matrix_topDEGs_rowZ.tsv"))

  # Plot heatmap
  pdf(file.path(OUTDIR, "Heatmap_topDEGs.pdf"), width = 9, height = 8)
  pheatmap::pheatmap(
    mat_scaled,
    annotation_col = ann_col,
    show_colnames = FALSE,
    show_rownames = TRUE,
    fontsize_row = 9,
    clustering_method = "complete",
    scale = "none",
    border_color = NA
  )
  dev.off()

  png(file.path(OUTDIR, "Heatmap_topDEGs.png"), width = 2400, height = 2000, res = 300)
  pheatmap::pheatmap(
    mat_scaled,
    annotation_col = ann_col,
    show_colnames = FALSE,
    show_rownames = TRUE,
    fontsize_row = 9,
    clustering_method = "complete",
    scale = "none",
    border_color = NA
  )
  dev.off()
} else {
  warning("Not enough significant DEGs for heatmap (need at least 2). Heatmap skipped.")
}

message("Plots saved to: ", normalizePath(OUTDIR))
