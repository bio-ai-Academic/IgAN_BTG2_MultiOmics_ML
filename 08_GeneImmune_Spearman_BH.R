#!/usr/bin/env Rscript
# 08_GeneImmune_Spearman_BH.R
# Purpose:
#   - Spearman correlation between gene expression and LM22 immune fractions
#   - Multiple testing correction: BH/FDR
#   - Outputs: full table, significant links, barplots, optional scatterplots
#
# Input (from Step07):
#   - CIBERSORT_LM22_filtered.tsv  (immune fractions + metrics; has sample_id)
#   - train_design_used.tsv        (sample_id, group)
#   - Expression matrix (optional but recommended):
#       from Step02: train_merged_quantile_combat.tsv (gene_symbol + samples)
#
# Outputs:
#   - GeneImmune_Spearman_All.tsv
#   - GeneImmune_Spearman_Significant.tsv
#   - Network_edges_gene_to_cells.tsv
#   - Barplot_TopCorrelations_*.pdf/png
#   - Scatter_Gene_Cell_*.pdf/png (optional selection)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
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

INDIR  <- get_arg("--indir", "results_step07")
OUTDIR <- get_arg("--outdir", "results_step08")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# Where expression matrix is (Step02 output)
EXPR_FILE <- get_arg("--expr", "results_step02/train/train_merged_quantile_combat.tsv")

# Inputs from Step07
CIB_FILT <- get_arg("--cib_filt", file.path(INDIR, "CIBERSORT_LM22_filtered.tsv"))
DESIGN   <- get_arg("--design",   file.path(INDIR, "train_design_used.tsv"))

# Genes to test (comma-separated). Default is BTG2,SOCS3
GENES_ARG <- get_arg("--genes", "BTG2,SOCS3")
GENES <- unique(str_split(GENES_ARG, pattern = ",")[[1]] %>% str_trim())

# Multiple testing correction
ADJ_METHOD <- get_arg("--adj", "BH")  # BH or fdr both are BH in R
FDR_CUTOFF <- as.numeric(get_arg("--fdr_cutoff", "0.05"))

# Optional: only keep correlations with abs(r) >= this
ABS_R_MIN <- as.numeric(get_arg("--abs_r_min", "0"))

# Optional scatterplot: provide cell patterns (comma-separated) to export scatter plots
SCATTER_CELLS <- get_arg("--scatter_cells", "follicular helper,dendritic.*activated,macrophages\\s*M0")
SCATTER_PATTERNS <- str_split(SCATTER_CELLS, pattern = ",")[[1]] %>% str_trim()

# -------------------------------
# Load CIBERSORT filtered fractions + design
# -------------------------------
if (!file.exists(CIB_FILT)) stop("Missing filtered CIBERSORT file: ", CIB_FILT)
if (!file.exists(DESIGN)) stop("Missing design file: ", DESIGN)

cib <- read_tsv(CIB_FILT, show_col_types = FALSE)
design <- read_tsv(DESIGN, show_col_types = FALSE)
stopifnot(all(c("sample_id") %in% colnames(cib)))
stopifnot(all(c("sample_id","group") %in% colnames(design)))

# Identify immune fraction columns:
# CIBERSORT filtered table may contain p_value/corr/R2 columns appended; remove them.
drop_cols <- intersect(colnames(cib), c("p_value","corr","R2","P.value","P-value","Correlation","RMSE"))
frac_cols <- setdiff(colnames(cib), c("sample_id", drop_cols))

# Merge group
meta <- design %>% select(sample_id, group)
cib2 <- cib %>% inner_join(meta, by = "sample_id")

# -------------------------------
# Load expression matrix and extract genes
# -------------------------------
if (!file.exists(EXPR_FILE)) stop("Missing expression matrix file: ", EXPR_FILE)

expr_df <- read_tsv(EXPR_FILE, show_col_types = FALSE)
if (!"gene_symbol" %in% colnames(expr_df)) stop("Expression file must contain 'gene_symbol'.")

expr_mat <- expr_df %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  column_to_rownames("gene_symbol") %>%
  as.matrix()
storage.mode(expr_mat) <- "double"

# Align to filtered samples
keep_samples <- cib2$sample_id
expr_mat <- expr_mat[, keep_samples, drop = FALSE]

# Build gene expression table
gene_expr <- tibble(sample_id = keep_samples)
for (g in GENES) {
  if (g %in% rownames(expr_mat)) {
    gene_expr[[g]] <- as.numeric(expr_mat[g, keep_samples])
  } else {
    gene_expr[[g]] <- NA_real_
    warning("Gene not found in expression matrix: ", g)
  }
}

dat <- cib2 %>% left_join(gene_expr, by = "sample_id")

# -------------------------------
# Spearman correlation + BH/FDR
# -------------------------------
one_test <- function(gene, cell_col) {
  x <- dat[[gene]]
  y <- dat[[cell_col]]
  ok <- is.finite(x) & is.finite(y)
  n_ok <- sum(ok)
  if (n_ok < 6) {
    return(tibble(gene = gene, cell_type = cell_col, n = n_ok, r = NA_real_, p = NA_real_))
  }
  tt <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  tibble(
    gene = gene,
    cell_type = cell_col,
    n = n_ok,
    r = unname(tt$estimate),
    p = tt$p.value
  )
}

res <- expand_grid(gene = GENES, cell_type = frac_cols) %>%
  group_by(gene) %>%
  group_modify(~{
    bind_rows(lapply(.x$cell_type, function(ct) one_test(.x$gene[1], ct)))
  }) %>%
  ungroup()

# Multiple correction within each gene (common in manuscripts)
res <- res %>%
  group_by(gene) %>%
  mutate(FDR = p.adjust(p, method = ADJ_METHOD)) %>%
  ungroup() %>%
  mutate(abs_r = abs(r)) %>%
  arrange(gene, FDR, desc(abs_r))

write_tsv(res, file.path(OUTDIR, "GeneImmune_Spearman_All.tsv"))

# Filter significant
sig <- res %>%
  filter(!is.na(FDR), FDR < FDR_CUTOFF, abs_r >= ABS_R_MIN)

write_tsv(sig, file.path(OUTDIR, "GeneImmune_Spearman_Significant.tsv"))

# Network edges table (gene -> immune cell)
# You can import this to Cytoscape directly.
edges <- sig %>%
  transmute(
    source = gene,
    target = cell_type,
    weight = r,
    p = p,
    FDR = FDR,
    n = n
  )

write_tsv(edges, file.path(OUTDIR, "Network_edges_gene_to_cells.tsv"))

# -------------------------------
# Barplot: Top correlations per gene
# -------------------------------
topN <- 10
for (g in GENES) {
  sub <- res %>%
    filter(gene == g, !is.na(r)) %>%
    arrange(desc(abs_r)) %>%
    slice_head(n = topN) %>%
    mutate(cell_type = factor(cell_type, levels = rev(cell_type)))

  if (nrow(sub) == 0) next

  p_bar <- ggplot(sub, aes(x = cell_type, y = r)) +
    geom_col() +
    coord_flip() +
    labs(
      title = paste0(g, " vs LM22 immune cells (Top ", topN, " by |r|)"),
      subtitle = "Spearman r; BH-adjusted FDR provided in output table",
      x = NULL, y = "Spearman r"
    ) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))

  ggsave(file.path(OUTDIR, paste0("Barplot_Top", topN, "_", g, ".pdf")),
         p_bar, width = 7.2, height = 5.2)
  ggsave(file.path(OUTDIR, paste0("Barplot_Top", topN, "_", g, ".png")),
         p_bar, width = 7.2, height = 5.2, dpi = 300)
}

# -------------------------------
# Optional: scatterplots for selected cells
# -------------------------------
find_col <- function(pattern, candidates) {
  hit <- candidates[str_detect(candidates, regex(pattern, ignore_case = TRUE))]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

scatter_one <- function(gene, cell_col) {
  if (is.na(cell_col) || !cell_col %in% colnames(dat)) return(NULL)
  df <- dat %>%
    select(sample_id, group, all_of(gene), all_of(cell_col)) %>%
    rename(gene_expr = all_of(gene), cell_fraction = all_of(cell_col))

  p <- ggplot(df, aes(x = gene_expr, y = cell_fraction)) +
    geom_point(size = 1.8) +
    stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
    geom_smooth(method = "lm", se = FALSE) +
    labs(
      title = paste0("Spearman correlation: ", gene, " vs ", cell_col),
      x = paste0(gene, " expression"),
      y = "Estimated immune fraction"
    ) +
    theme_bw(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 11))
  p
}

for (g in GENES) {
  if (!g %in% colnames(dat)) next
  for (pat in SCATTER_PATTERNS) {
    cc <- find_col(pat, frac_cols)
    p_sc <- scatter_one(g, cc)
    if (is.null(p_sc)) next
    tag <- str_replace_all(pat, "[^A-Za-z0-9]+", "_")
    ggsave(file.path(OUTDIR, paste0("Scatter_", g, "_", tag, ".pdf")),
           p_sc, width = 6.2, height = 5.2)
    ggsave(file.path(OUTDIR, paste0("Scatter_", g, "_", tag, ".png")),
           p_sc, width = 6.2, height = 5.2, dpi = 300)
  }
}

# -------------------------------
# Summary message
# -------------------------------
message("Done. Step08 outputs in: ", normalizePath(OUTDIR))
message("Key tables:")
message(" - GeneImmune_Spearman_All.tsv")
message(" - GeneImmune_Spearman_Significant.tsv")
message(" - Network_edges_gene_to_cells.tsv")
