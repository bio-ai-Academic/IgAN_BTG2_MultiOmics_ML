#!/usr/bin/env Rscript
# 02_merge_combat_pca.R
# Purpose: Build training/validation cohorts, quantile normalize, ComBat batch correction, PCA evaluation
# Input: Step01 outputs: {GSE}_gene_expression.tsv and {GSE}_sample_metadata.tsv
# Output: merged matrices + metadata + PCA plots (pre/post ComBat)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(limma)
  library(sva)
  library(ggplot2)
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

INDIR <- get_arg("--indir", "results_step01")
OUTDIR <- get_arg("--outdir", "results_step02")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

GSE_TRAIN <- c("GSE115857", "GSE116626")
GSE_VALID <- c("GSE93798",  "GSE35487")

set.seed(20251215)  # fixed seed for any stochastic operations (not required for PCA/ComBat but keeps pipeline deterministic)

# -------------------------------
# Helpers
# -------------------------------
read_expr <- function(gse_id, indir) {
  f <- file.path(indir, paste0(gse_id, "_gene_expression.tsv"))
  if (!file.exists(f)) stop("Missing expression file: ", f)
  df <- readr::read_tsv(f, show_col_types = FALSE)
  if (!"gene_symbol" %in% colnames(df)) stop("Expression file missing 'gene_symbol' column: ", f)
  mat <- df %>%
    distinct(gene_symbol, .keep_all = TRUE) %>%
    column_to_rownames("gene_symbol") %>%
    as.matrix()
  storage.mode(mat) <- "double"
  mat
}

read_meta <- function(gse_id, indir) {
  f <- file.path(indir, paste0(gse_id, "_sample_metadata.tsv"))
  if (!file.exists(f)) stop("Missing metadata file: ", f)
  df <- readr::read_tsv(f, show_col_types = FALSE)
  if (!"sample_id" %in% colnames(df)) stop("Metadata file missing 'sample_id' column: ", f)
  df
}

# Attempt to derive disease group from phenotype metadata using deterministic rules.
# Returns: factor with levels c("Control","IgAN")
infer_group <- function(meta_df) {
  # Candidate text fields (GEO often stores group info here)
  cand_cols <- intersect(
    c("title", "source_name_ch1", "description", "characteristics_ch1",
      "characteristics_ch1.1", "characteristics_ch1.2", "characteristics_ch1.3",
      "disease", "disease_state", "group", "phenotype", "clinical_information"),
    colnames(meta_df)
  )

  # If GEO has multiple characteristics columns, include all of them
  if (!any(str_starts(colnames(meta_df), "characteristics_ch1")) && "characteristics_ch1" %in% colnames(meta_df)) {
    cand_cols <- unique(c(cand_cols, "characteristics_ch1"))
  } else {
    char_cols <- colnames(meta_df)[str_starts(colnames(meta_df), "characteristics_ch1")]
    cand_cols <- unique(c(cand_cols, char_cols))
  }

  if (length(cand_cols) == 0) {
    stop("Cannot infer disease status: no recognizable phenotype columns in metadata.")
  }

  txt <- meta_df %>%
    transmute(.row = row_number(),
              .text = apply(select(., all_of(cand_cols)), 1, function(x) paste(na.omit(as.character(x)), collapse = " | "))) %>%
    mutate(.text = str_to_lower(.text))

  # Deterministic regex rules
  # IgAN positive patterns
  pat_igan <- "(iga\\s*nephropathy|iga nephropathy|igan|berger|berger'?s|iga\\s*gn|iga\\s*glomerulonephritis)"
  # Control patterns
  pat_ctrl <- "(control|normal|healthy|donor|living\\s*donor|baseline|non-igan|non\\s*igan|reference)"

  is_igan <- str_detect(txt$.text, pat_igan)
  is_ctrl <- str_detect(txt$.text, pat_ctrl)

  # Resolve conflicts deterministically:
  # - If both TRUE, prioritize explicit non-IgAN/control wording, else IgAN
  # - If neither TRUE -> unresolved
  grp <- rep(NA_character_, nrow(meta_df))
  grp[is_ctrl & !is_igan] <- "Control"
  grp[is_igan & !is_ctrl] <- "IgAN"
  grp[is_ctrl & is_igan] <- "Control"

  unresolved <- which(is.na(grp))
  if (length(unresolved) > 0) {
    preview <- meta_df[unresolved, , drop = FALSE] %>%
      mutate(.combined_text = txt$.text[unresolved]) %>%
      select(sample_id, any_of(cand_cols), .combined_text) %>%
      head(20)
    write_tsv(preview, file.path(OUTDIR, "unresolved_samples_preview.tsv"))

    stop(
      "Disease status inference failed for ", length(unresolved),
      " samples. A preview has been saved to: ",
      file.path(OUTDIR, "unresolved_samples_preview.tsv"),
      "\nProvide explicit labels in metadata or adjust inference rules."
    )
  }

  factor(grp, levels = c("Control", "IgAN"))
}

# Merge a set of GSE matrices within a cohort using gene intersection
merge_by_gene_intersection <- function(gse_ids, indir) {
  expr_list <- lapply(gse_ids, read_expr, indir = indir)
  common_genes <- Reduce(intersect, lapply(expr_list, rownames))
  if (length(common_genes) < 1000) {
    warning("Common gene intersection is small (", length(common_genes), "). Check annotation consistency.")
  }

  expr_list2 <- lapply(seq_along(expr_list), function(i) {
    m <- expr_list[[i]][common_genes, , drop = FALSE]
    # Keep gene order consistent
    m[order(rownames(m)), , drop = FALSE]
  })
  common_genes <- sort(common_genes)

  expr_list2 <- lapply(expr_list, function(m) m[common_genes, , drop = FALSE])

  meta_list <- lapply(gse_ids, read_meta, indir = indir)

  # Create unified metadata with batch and group
  meta2 <- bind_rows(lapply(seq_along(gse_ids), function(i) {
    gse <- gse_ids[i]
    md <- meta_list[[i]]
    md <- md %>%
      mutate(sample_id = as.character(sample_id),
             dataset = gse)
    md
  }))

  # After binding, infer group per row deterministically
  meta2 <- meta2 %>%
    group_by(dataset) %>%
    group_modify(~{
      .x$group <- infer_group(.x)
      .x
    }) %>%
    ungroup()

  # Build merged expression matrix with sample_id columns in same order as metadata
  expr_merged <- do.call(cbind, lapply(seq_along(gse_ids), function(i) {
    gse <- gse_ids[i]
    m <- expr_list2[[i]]
    # Ensure sample IDs are consistent with meta
    m
  }))

  # Ensure column names exist
  if (is.null(colnames(expr_merged)) || any(colnames(expr_merged) == "")) {
    stop("Expression matrix has missing sample IDs in column names.")
  }

  # Keep metadata only for samples present
  meta2 <- meta2 %>% filter(sample_id %in% colnames(expr_merged))

  # Reorder metadata to match expression columns
  meta2 <- meta2 %>% slice(match(colnames(expr_merged), sample_id))
  stopifnot(all(meta2$sample_id == colnames(expr_merged)))

  list(expr = expr_merged, meta = meta2)
}

# PCA plotting helper
plot_pca <- function(expr_mat, meta_df, out_prefix, title) {
  # PCA on samples
  x <- t(expr_mat)
  p <- prcomp(x, center = TRUE, scale. = TRUE)

  pc_df <- as.data.frame(p$x[, 1:5, drop = FALSE]) %>%
    rownames_to_column("sample_id") %>%
    left_join(meta_df %>% select(sample_id, dataset, group), by = "sample_id")

  var_expl <- (p$sdev^2) / sum(p$sdev^2)
  pc1 <- round(100 * var_expl[1], 2)
  pc2 <- round(100 * var_expl[2], 2)

  g <- ggplot(pc_df, aes(x = PC1, y = PC2, shape = group, color = dataset)) +
    geom_point(size = 2.2, alpha = 0.85) +
    labs(
      title = title,
      x = paste0("PC1 (", pc1, "%)"),
      y = paste0("PC2 (", pc2, "%)")
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "right"
    )

  # Save plot
  ggsave(filename = paste0(out_prefix, "_PCA_PC1_PC2.pdf"), plot = g, width = 7.5, height = 5.5)
  ggsave(filename = paste0(out_prefix, "_PCA_PC1_PC2.png"), plot = g, width = 7.5, height = 5.5, dpi = 300)

  # Save coordinates
  write_tsv(pc_df, paste0(out_prefix, "_PCA_scores.tsv"))

  invisible(list(pca = p, scores = pc_df))
}

write_expr_tsv <- function(mat, path) {
  df <- as.data.frame(mat) %>% rownames_to_column("gene_symbol")
  write_tsv(df, path)
}

# -------------------------------
# Cohort processing function
# -------------------------------
process_cohort <- function(cohort_name, gse_ids) {
  message("\n=== Processing cohort: ", cohort_name, " ===")
  merged <- merge_by_gene_intersection(gse_ids, indir = INDIR)
  expr_raw <- merged$expr
  meta <- merged$meta

  message("Merged matrix (raw) dim: ", nrow(expr_raw), " x ", ncol(expr_raw))
  message("Group counts:")
  print(table(meta$group, meta$dataset))

  out_dir <- file.path(OUTDIR, cohort_name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_prefix <- file.path(out_dir, cohort_name)

  # Save raw merged
  write_expr_tsv(expr_raw, paste0(out_prefix, "_merged_raw.tsv"))
  write_tsv(meta, paste0(out_prefix, "_metadata.tsv"))

  # PCA before any normalization/correction
  plot_pca(expr_raw, meta, paste0(out_prefix, "_raw"), paste0(cohort_name, ": PCA (raw)"))

  # Quantile normalization across all samples in the cohort (as described)
  # Note: normalizeBetweenArrays expects features in rows, samples in columns
  expr_qn <- limma::normalizeBetweenArrays(expr_raw, method = "quantile")
  write_expr_tsv(expr_qn, paste0(out_prefix, "_merged_quantile.tsv"))
  plot_pca(expr_qn, meta, paste0(out_prefix, "_quantile"), paste0(cohort_name, ": PCA (quantile normalized)"))

  # ComBat batch correction within cohort; batch = dataset, covariate includes group
  batch <- factor(meta$dataset)
  group <- factor(meta$group, levels = c("Control", "IgAN"))
  mod <- model.matrix(~ group)

  expr_combat <- sva::ComBat(dat = expr_qn, batch = batch, mod = mod, par.prior = TRUE, prior.plots = FALSE)
  write_expr_tsv(expr_combat, paste0(out_prefix, "_merged_quantile_combat.tsv"))
  plot_pca(expr_combat, meta, paste0(out_prefix, "_combat"), paste0(cohort_name, ": PCA (ComBat corrected)"))

  # Save design tables for downstream limma/ML
  design_df <- meta %>%
    transmute(sample_id, dataset, batch = as.character(dataset), group = as.character(group))
  write_tsv(design_df, paste0(out_prefix, "_design.tsv"))

  message("Saved outputs to: ", normalizePath(out_dir))
  invisible(list(raw = expr_raw, qn = expr_qn, combat = expr_combat, meta = meta))
}

# -------------------------------
# Run training + validation cohorts
# -------------------------------
train_res <- process_cohort("train", GSE_TRAIN)
valid_res <- process_cohort("valid", GSE_VALID)

# Write a global summary
summary_df <- tibble(
  cohort = c("train", "valid"),
  gse_ids = c(paste(GSE_TRAIN, collapse = "+"), paste(GSE_VALID, collapse = "+")),
  n_gene_raw = c(nrow(train_res$raw), nrow(valid_res$raw)),
  n_sample = c(ncol(train_res$raw), ncol(valid_res$raw))
)
write_tsv(summary_df, file.path(OUTDIR, "step02_summary.tsv"))

message("\nDone. Step02 outputs in: ", normalizePath(OUTDIR))
message("Key files: step02_summary.tsv, train/*, valid/*")
