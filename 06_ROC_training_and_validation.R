#!/usr/bin/env Rscript
# 06_ROC_training_and_validation.R
# Purpose: ROC + AUC + 95% CI for BTG2 & SOCS3
# Datasets: training + two external validation cohorts

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(pROC)
  library(ggplot2)
})

# -------------------------------
# Args
# -------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  args[idx + 1]
}

INDIR  <- get_arg("--indir", "results_step02")
OUTDIR <- get_arg("--outdir", "results_step06")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

GENES <- c("BTG2", "SOCS3")

# -------------------------------
# Helper: ROC for one dataset
# -------------------------------
run_roc <- function(expr_file, design_file, cohort_name) {

  expr <- read_tsv(expr_file, show_col_types = FALSE)
  design <- read_tsv(design_file, show_col_types = FALSE)

  stopifnot(all(c("gene_symbol") %in% colnames(expr)))
  stopifnot(all(c("sample_id", "group") %in% colnames(design)))

  expr_mat <- expr %>%
    distinct(gene_symbol, .keep_all = TRUE) %>%
    column_to_rownames("gene_symbol") %>%
    as.matrix()

  design <- design %>% filter(sample_id %in% colnames(expr_mat))
  expr_mat <- expr_mat[, design$sample_id, drop = FALSE]

  y <- factor(design$group, levels = c("Control", "IgAN"))

  roc_results <- list()
  plot_list <- list()

  for (g in GENES) {
    if (!g %in% rownames(expr_mat)) next

    x <- as.numeric(expr_mat[g, ])

    roc_obj <- roc(
      response = y,
      predictor = x,
      levels = c("Control", "IgAN"),
      direction = "<",
      ci = TRUE,
      quiet = TRUE
    )

    auc_ci <- ci.auc(roc_obj, method = "delong")

    roc_results[[g]] <- tibble(
      cohort = cohort_name,
      gene = g,
      AUC = as.numeric(auc(roc_obj)),
      CI_lower = auc_ci[1],
      CI_upper = auc_ci[3]
    )

    df_plot <- tibble(
      specificity = rev(roc_obj$specificities),
      sensitivity = rev(roc_obj$sensitivities)
    )

    p <- ggplot(df_plot, aes(x = 1 - specificity, y = sensitivity)) +
      geom_line(size = 1.2) +
      geom_abline(linetype = "dashed") +
      labs(
        title = paste0(cohort_name, " - ", g),
        subtitle = sprintf(
          "AUC = %.3f (95%% CI %.3f–%.3f)",
          auc_ci[2], auc_ci[1], auc_ci[3]
        ),
        x = "False Positive Rate",
        y = "True Positive Rate"
      ) +
      theme_bw(base_size = 12) +
      theme(
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 10)
      )

    plot_list[[g]] <- p
  }

  list(
    stats = bind_rows(roc_results),
    plots = plot_list
  )
}

# -------------------------------
# Run ROC for all cohorts
# -------------------------------
all_stats <- list()

# 1) Training cohort
res_train <- run_roc(
  expr_file   = file.path(INDIR, "train", "train_merged_quantile_combat.tsv"),
  design_file = file.path(INDIR, "train", "train_design.tsv"),
  cohort_name = "Training"
)

# 2) GSE93798
res_93798 <- run_roc(
  expr_file   = file.path(INDIR, "validation_GSE93798", "expr.tsv"),
  design_file = file.path(INDIR, "validation_GSE93798", "design.tsv"),
  cohort_name = "GSE93798"
)

# 3) GSE35487
res_35487 <- run_roc(
  expr_file   = file.path(INDIR, "validation_GSE35487", "expr.tsv"),
  design_file = file.path(INDIR, "validation_GSE35487", "design.tsv"),
  cohort_name = "GSE35487"
)

all_stats <- bind_rows(
  res_train$stats,
  res_93798$stats,
  res_35487$stats
)

write_tsv(all_stats, file.path(OUTDIR, "ROC_AUC_95CI_summary.tsv"))

# -------------------------------
# Save plots
# -------------------------------
save_plots <- function(res, cohort) {
  for (g in names(res$plots)) {
    ggsave(
      file.path(OUTDIR, paste0("ROC_", cohort, "_", g, ".pdf")),
      res$plots[[g]],
      width = 5.5, height = 5
    )
    ggsave(
      file.path(OUTDIR, paste0("ROC_", cohort, "_", g, ".png")),
      res$plots[[g]],
      width = 5.5, height = 5, dpi = 300
    )
  }
}

save_plots(res_train, "Training")
save_plots(res_93798, "GSE93798")
save_plots(res_35487, "GSE35487")

message("ROC analysis completed.")
message("Summary table: results_step06/ROC_AUC_95CI_summary.tsv")
