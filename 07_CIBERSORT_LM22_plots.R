#!/usr/bin/env Rscript
# 07_CIBERSORT_LM22_plots.R
# Purpose:
#   - CIBERSORT immune deconvolution (LM22)
#   - Filter samples: P < 0.05 and R^2 > 0.85 (R^2 = Correlation^2)
#   - Violin plots (IgAN vs Control) + BH correction
#   - Immune cell correlation heatmap (Pearson r and p)
#   - Spearman correlations: BTG2 (and SOCS3 optional) vs selected immune cells
#
# Inputs:
#   Step02 training cohort expression matrix (ComBat corrected) + design table
#   CIBERSORT.R script + LM22 signature matrix (local files)
#
# Outputs:
#   - CIBERSORT raw and filtered proportion tables
#   - Filter summary
#   - Violin plots for 22 cell types
#   - Correlation heatmap among immune cell fractions
#   - Scatter plots: BTG2 vs Tfh, Activated DC, M0 Macrophages (plus SOCS3 if requested)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(corrplot)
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
OUTDIR <- get_arg("--outdir", "results_step07")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

expr_file   <- get_arg("--expr",   file.path(INDIR, "train", "train_merged_quantile_combat.tsv"))
design_file <- get_arg("--design", file.path(INDIR, "train", "train_design.tsv"))

# Folder that contains:
#   - CIBERSORT.R
#   - LM22.txt (or LM22.tsv)
CIBERSORT_DIR <- get_arg("--cibersort_dir", "CIBERSORT_assets")
CIBERSORT_R <- get_arg("--cibersort_r", file.path(CIBERSORT_DIR, "CIBERSORT.R"))
LM22_FILE   <- get_arg("--lm22",        file.path(CIBERSORT_DIR, "LM22.txt"))

# CIBERSORT params
PERM <- as.integer(get_arg("--perm", "1000"))
QN   <- as.logical(tolower(get_arg("--qn", "true")) %in% c("true","t","1","yes","y"))

# Filtering thresholds (as manuscript)
P_CUTOFF <- as.numeric(get_arg("--p_cutoff", "0.05"))
R2_CUTOFF <- as.numeric(get_arg("--r2_cutoff", "0.85"))

# For correlation heatmap filter
R_ABS_MIN <- as.numeric(get_arg("--corr_abs", "0.3"))
P_CORR_MAX <- as.numeric(get_arg("--corr_p", "0.05"))

# Genes of interest
GENES <- unique(c("BTG2", "SOCS3"))

set.seed(20251215)

# -------------------------------
# Load expression + design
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

# Align sample order
design_df <- design_df %>% filter(sample_id %in% colnames(expr_mat))
expr_mat <- expr_mat[, design_df$sample_id, drop = FALSE]

group <- factor(design_df$group, levels = c("Control", "IgAN"))
if (any(is.na(group))) stop("Group contains NA. Check design labels (Control/IgAN).")

write_tsv(design_df, file.path(OUTDIR, "train_design_used.tsv"))

# -------------------------------
# Run CIBERSORT
# -------------------------------
if (!file.exists(CIBERSORT_R)) stop("Missing CIBERSORT script: ", CIBERSORT_R)
if (!file.exists(LM22_FILE)) stop("Missing LM22 signature matrix file: ", LM22_FILE)

source(CIBERSORT_R)

# CIBERSORT expects:
#   - mixture file: gene symbols in first column, samples as remaining columns
mix_file <- file.path(OUTDIR, "CIBERSORT_mixture_input.tsv")
write_tsv(expr_df %>% distinct(gene_symbol, .keep_all = TRUE), mix_file)

# Run (returns a data.frame with 22 cell types + P-value, Correlation, RMSE)
cs_res <- CIBERSORT(sig_matrix = LM22_FILE, mixture_file = mix_file,
                    perm = PERM, QN = QN)

# Save raw result
cs_raw_file <- file.path(OUTDIR, "CIBERSORT_LM22_raw.tsv")
write_tsv(cs_res %>% rownames_to_column("sample_id"), cs_raw_file)

# -------------------------------
# Sample filtering: P < 0.05 and R^2 > 0.85
# -------------------------------
# CIBERSORT output columns vary slightly; handle robustly:
# typical: "P-value", "Correlation", "RMSE"
p_col <- intersect(colnames(cs_res), c("P-value", "P.value", "PValue"))
cor_col <- intersect(colnames(cs_res), c("Correlation", "Cor", "Pearson.Correlation"))

if (length(p_col) == 0) stop("CIBERSORT output missing P-value column.")
if (length(cor_col) == 0) stop("CIBERSORT output missing Correlation column.")

p_col <- p_col[1]
cor_col <- cor_col[1]

cs_tbl <- cs_res %>%
  rownames_to_column("sample_id") %>%
  mutate(
    p_value = .data[[p_col]],
    corr = .data[[cor_col]],
    R2 = corr^2
  )

# Keep only LM22 immune fractions (first 22 columns) + computed metrics
# Identify immune fraction columns: all numeric columns except diagnostics
diag_cols <- c(p_col, cor_col, "RMSE")
frac_cols <- setdiff(colnames(cs_res), diag_cols)

# Ensure 22 cell columns exist
if (length(frac_cols) < 22) warning("Fraction columns < 22; check LM22 / CIBERSORT output format.")

cs_frac <- cs_tbl %>%
  select(sample_id, all_of(frac_cols), p_value, corr, R2)

# Filter
cs_filt <- cs_frac %>%
  filter(p_value < P_CUTOFF, R2 > R2_CUTOFF)

# Save filtered
write_tsv(cs_frac, file.path(OUTDIR, "CIBERSORT_LM22_with_metrics.tsv"))
write_tsv(cs_filt, file.path(OUTDIR, "CIBERSORT_LM22_filtered.tsv"))

filter_summary <- tibble(
  n_total = nrow(cs_frac),
  n_pass_p = sum(cs_frac$p_value < P_CUTOFF),
  n_pass_r2 = sum(cs_frac$R2 > R2_CUTOFF),
  n_pass_both = nrow(cs_filt),
  mean_R2_all = mean(cs_frac$R2, na.rm = TRUE),
  mean_R2_filtered = mean(cs_filt$R2, na.rm = TRUE)
)
write_tsv(filter_summary, file.path(OUTDIR, "CIBERSORT_filter_summary.tsv"))

message("CIBERSORT samples: total=", nrow(cs_frac),
        " | filtered=", nrow(cs_filt),
        " (P<", P_CUTOFF, " & R2>", R2_CUTOFF, ")")

# -------------------------------
# Merge group labels + (optional) gene expression for correlation
# -------------------------------
meta <- design_df %>%
  select(sample_id, group) %>%
  mutate(group = factor(group, levels = c("Control", "IgAN")))

cs_filt2 <- cs_filt %>%
  inner_join(meta, by = "sample_id")

# Extract gene expression for BTG2/SOCS3 (from expression matrix)
gene_expr <- tibble(sample_id = colnames(expr_mat))
for (g in GENES) {
  if (g %in% rownames(expr_mat)) {
    gene_expr[[g]] <- as.numeric(expr_mat[g, gene_expr$sample_id])
  } else {
    gene_expr[[g]] <- NA_real_
    warning("Gene not found in expression matrix: ", g)
  }
}

cs_filt3 <- cs_filt2 %>%
  left_join(gene_expr, by = "sample_id")

# -------------------------------
# 1) Violin plot: 22 immune cell fractions (IgAN vs Control)
# -------------------------------
long_df <- cs_filt3 %>%
  select(sample_id, group, all_of(frac_cols)) %>%
  pivot_longer(cols = all_of(frac_cols), names_to = "cell_type", values_to = "fraction")

# Wilcoxon test per cell type + BH correction
stat_df <- long_df %>%
  group_by(cell_type) %>%
  summarise(
    p = tryCatch(wilcox.test(fraction ~ group)$p.value, error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(FDR = p.adjust(p, method = "BH")) %>%
  arrange(FDR)

write_tsv(stat_df, file.path(OUTDIR, "Violin_IgAN_vs_Control_Wilcoxon_BH.tsv"))

# Plot (faceted violins, no manual colors)
p_violin <- ggplot(long_df, aes(x = group, y = fraction)) +
  geom_violin(trim = TRUE) +
  geom_boxplot(width = 0.18, outlier.size = 0.6) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 6) +
  labs(
    title = "CIBERSORT (LM22) immune infiltration",
    subtitle = paste0("Filtered samples: P<", P_CUTOFF, " & R^2>", R2_CUTOFF,
                      " | Wilcoxon test + BH correction"),
    x = NULL, y = "Estimated fraction"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    strip.text = element_text(size = 8)
  )

ggsave(file.path(OUTDIR, "Violin_LM22_allcells.pdf"), p_violin, width = 16, height = 10)
ggsave(file.path(OUTDIR, "Violin_LM22_allcells.png"), p_violin, width = 16, height = 10, dpi = 300)

# -------------------------------
# 2) Immune cell correlation heatmap (Pearson r and p)
# -------------------------------
# Correlation computed across filtered samples
mat_frac <- cs_filt3 %>%
  select(all_of(frac_cols)) %>%
  as.matrix()
storage.mode(mat_frac) <- "double"

cor_mat <- cor(mat_frac, method = "pearson", use = "pairwise.complete.obs")

# Compute p-values for correlation matrix
cor_pmat <- matrix(NA_real_, nrow = ncol(mat_frac), ncol = ncol(mat_frac),
                   dimnames = list(colnames(mat_frac), colnames(mat_frac)))

for (i in seq_len(ncol(mat_frac))) {
  for (j in seq_len(ncol(mat_frac))) {
    if (i == j) {
      cor_pmat[i, j] <- 0
    } else {
      tmp <- suppressWarnings(cor.test(mat_frac[, i], mat_frac[, j], method = "pearson"))
      cor_pmat[i, j] <- tmp$p.value
    }
  }
}

# Save correlation matrices
write_tsv(as.data.frame(cor_mat) %>% rownames_to_column("cell_type"),
          file.path(OUTDIR, "ImmuneCell_PearsonR_matrix.tsv"))
write_tsv(as.data.frame(cor_pmat) %>% rownames_to_column("cell_type"),
          file.path(OUTDIR, "ImmuneCell_PearsonP_matrix.tsv"))

# Mask correlations that do not meet |r| and p thresholds (as in your figure note)
mask <- (abs(cor_mat) >= R_ABS_MIN) & (cor_pmat <= P_CORR_MAX)
cor_plot_mat <- cor_mat
cor_plot_mat[!mask] <- NA_real_
diag(cor_plot_mat) <- 1

pdf(file.path(OUTDIR, "ImmuneCell_CorrelationHeatmap_filtered.pdf"), width = 10, height = 10)
corrplot::corrplot(cor_plot_mat, method = "color", type = "upper",
                   tl.cex = 0.7, na.label = " ",
                   title = paste0("Immune cell correlations (|r|>=", R_ABS_MIN,
                                  ", p<=", P_CORR_MAX, ")"),
                   mar = c(0,0,2,0))
dev.off()

png(file.path(OUTDIR, "ImmuneCell_CorrelationHeatmap_filtered.png"), width = 3000, height = 3000, res = 300)
corrplot::corrplot(cor_plot_mat, method = "color", type = "upper",
                   tl.cex = 0.7, na.label = " ",
                   title = paste0("Immune cell correlations (|r|>=", R_ABS_MIN,
                                  ", p<=", P_CORR_MAX, ")"),
                   mar = c(0,0,2,0))
dev.off()

# -------------------------------
# 3) Scatter plots: BTG2 vs selected immune cells (Spearman) + BH correction
# -------------------------------
# Map common names used in manuscripts to LM22 column names.
# LM22 commonly includes: "T cells follicular helper", "Dendritic cells activated", "Macrophages M0"
# Use robust matching.
find_col <- function(pattern, candidates) {
  hit <- candidates[str_detect(candidates, regex(pattern, ignore_case = TRUE))]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

col_tfh <- find_col("follicular helper", frac_cols)
col_dcA <- find_col("dendritic.*activated", frac_cols)
col_m0  <- find_col("macrophages\\s*M0", frac_cols)

targets <- tibble(
  label = c("Tfh", "Activated_Dendritic", "Macrophages_M0"),
  cell_col = c(col_tfh, col_dcA, col_m0)
)

if (any(is.na(targets$cell_col))) {
  warning("Some target LM22 columns not found. Found: ",
          paste(targets$label, targets$cell_col, sep = "=", collapse = "; "))
}

# Compute Spearman correlations for BTG2 (and SOCS3 optionally) vs all cell types
corr_gene_cell <- function(gene) {
  if (!gene %in% colnames(cs_filt3)) return(tibble())
  out <- lapply(frac_cols, function(ct) {
    x <- cs_filt3[[gene]]
    yv <- cs_filt3[[ct]]
    ok <- is.finite(x) & is.finite(yv)
    if (sum(ok) < 6) return(tibble(gene = gene, cell_type = ct, r = NA_real_, p = NA_real_))
    tt <- suppressWarnings(cor.test(x[ok], yv[ok], method = "spearman"))
    tibble(gene = gene, cell_type = ct, r = unname(tt$estimate), p = tt$p.value)
  })
  bind_rows(out) %>%
    mutate(FDR = p.adjust(p, method = "BH")) %>%
    arrange(FDR)
}

btg2_corr <- corr_gene_cell("BTG2")
socs3_corr <- corr_gene_cell("SOCS3")

write_tsv(btg2_corr, file.path(OUTDIR, "Spearman_BTg2_vs_LM22cells_BH.tsv"))
write_tsv(socs3_corr, file.path(OUTDIR, "Spearman_SOCS3_vs_LM22cells_BH.tsv"))

# Make scatter plot function (Spearman r/p)
scatter_one <- function(gene, cell_col, title_prefix) {
  if (is.na(cell_col) || !cell_col %in% colnames(cs_filt3)) return(NULL)
  df <- cs_filt3 %>% select(sample_id, group, all_of(gene), all_of(cell_col)) %>%
    rename(gene_expr = all_of(gene), cell_fraction = all_of(cell_col))

  p <- ggplot(df, aes(x = gene_expr, y = cell_fraction)) +
    geom_point(size = 1.8) +
    stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
    geom_smooth(method = "lm", se = FALSE) +
    labs(
      title = paste0(title_prefix, ": ", gene, " vs ", cell_col),
      x = paste0(gene, " expression"),
      y = "Estimated fraction"
    ) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 11))
  p
}

for (gene in intersect(GENES, colnames(cs_filt3))) {
  for (i in seq_len(nrow(targets))) {
    p_sc <- scatter_one(gene, targets$cell_col[i], "Spearman correlation")
    if (is.null(p_sc)) next
    out_prefix <- paste0("Scatter_", gene, "_", targets$label[i])
    ggsave(file.path(OUTDIR, paste0(out_prefix, ".pdf")), p_sc, width = 6.2, height = 5.2)
    ggsave(file.path(OUTDIR, paste0(out_prefix, ".png")), p_sc, width = 6.2, height = 5.2, dpi = 300)
  }
}

message("Done. Step07 outputs in: ", normalizePath(OUTDIR))
message("Key outputs: Violin_LM22_allcells.*, ImmuneCell_CorrelationHeatmap_filtered.*, Scatter_*.")
