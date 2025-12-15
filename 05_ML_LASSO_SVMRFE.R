#!/usr/bin/env Rscript
# 05_ML_LASSO_SVMRFE.R
# Purpose: Feature selection by LASSO + SVM-RFE, then intersect features (IgAN vs Control)
# Input: Step02 training cohort outputs (ComBat corrected expression + design)
# Output: selected gene sets + intersection + diagnostic plots/data

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(glmnet)
  library(caret)
  library(kernlab)
  library(e1071)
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

INDIR <- get_arg("--indir", "results_step02")
OUTDIR <- get_arg("--outdir", "results_step05")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

expr_file   <- get_arg("--expr",   file.path(INDIR, "train", "train_merged_quantile_combat.tsv"))
design_file <- get_arg("--design", file.path(INDIR, "train", "train_design.tsv"))

# SVM-RFE parameters
RFE_FOLDS <- as.integer(get_arg("--rfe_folds", "10"))
RFE_REPEATS <- as.integer(get_arg("--rfe_repeats", "1"))  # keep 1 to match common manuscript style
MAX_FEATURES <- as.integer(get_arg("--rfe_max_features", "50")) # size candidates for rfeSizes
SEED <- as.integer(get_arg("--seed", "20251215"))

set.seed(SEED)

# -------------------------------
# Load data
# -------------------------------
if (!file.exists(expr_file)) stop("Missing expression file: ", expr_file)
if (!file.exists(design_file)) stop("Missing design file: ", design_file)

expr_df <- read_tsv(expr_file, show_col_types = FALSE)
if (!"gene_symbol" %in% colnames(expr_df)) stop("Expression file must contain 'gene_symbol'.")
expr_mat <- expr_df %>%
  distinct(gene_symbol, .keep_all = TRUE) %>%
  column_to_rownames("gene_symbol") %>%
  as.matrix()
storage.mode(expr_mat) <- "double"

design_df <- read_tsv(design_file, show_col_types = FALSE)
stopifnot(all(c("sample_id", "group") %in% colnames(design_df)))

# Align
samples <- design_df$sample_id
expr_mat <- expr_mat[, samples, drop = FALSE]

y <- factor(design_df$group, levels = c("Control", "IgAN"))
if (any(is.na(y))) stop("Group contains NA. Check design file.")
write_tsv(design_df, file.path(OUTDIR, "train_design_used.tsv"))

# Machine learning expects samples as rows, features as columns
x <- t(expr_mat)  # n_sample x n_gene

# Remove near-zero variance features (stabilizes both glmnet and SVM)
nzv <- caret::nearZeroVar(x, saveMetrics = TRUE)
x2 <- x[, !nzv$nzv, drop = FALSE]

# Standardize features for ML (glmnet will standardize internally; we also keep scaled version for SVM)
x_scaled <- scale(x2)

message("ML matrix: ", nrow(x_scaled), " samples x ", ncol(x_scaled), " features")

# -------------------------------
# 1) LASSO logistic regression (glmnet)
# -------------------------------
# Encode response as 0/1 for binomial
y_bin <- ifelse(y == "IgAN", 1, 0)

cvfit <- cv.glmnet(
  x = as.matrix(x_scaled),
  y = y_bin,
  family = "binomial",
  alpha = 1,
  nfolds = 10,
  type.measure = "deviance",
  standardize = FALSE
)

# λ_min (as manuscript)
lambda_min <- cvfit$lambda.min
lambda_1se <- cvfit$lambda.1se

coef_min <- coef(cvfit, s = "lambda.min")
coef_df <- as.matrix(coef_min) %>%
  as.data.frame() %>%
  rownames_to_column("feature") %>%
  rename(coef = 1) %>%
  filter(feature != "(Intercept)") %>%
  arrange(desc(abs(coef)))

lasso_genes <- coef_df %>% filter(coef != 0) %>% pull(feature)

write_tsv(tibble(lambda_min = lambda_min, lambda_1se = lambda_1se),
          file.path(OUTDIR, "LASSO_lambda.tsv"))
write_tsv(coef_df, file.path(OUTDIR, "LASSO_coefficients_lambda_min.tsv"))
write_tsv(tibble(gene_symbol = lasso_genes),
          file.path(OUTDIR, "LASSO_selected_genes.tsv"))

# Plot CV curve
p_cv <- ggplot(data.frame(
  lambda = cvfit$lambda,
  cvm = cvfit$cvm,
  cvs = cvfit$cvsd
), aes(x = log(lambda), y = cvm)) +
  geom_point(size = 1.2) +
  geom_errorbar(aes(ymin = cvm - cvs, ymax = cvm + cvs), width = 0.08) +
  geom_vline(xintercept = log(lambda_min), linetype = "dashed") +
  geom_vline(xintercept = log(lambda_1se), linetype = "dotted") +
  labs(title = "LASSO (cv.glmnet) cross-validation", x = "log(lambda)", y = "CV deviance") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(OUTDIR, "LASSO_CV_curve.pdf"), p_cv, width = 7.2, height = 5.2)
ggsave(file.path(OUTDIR, "LASSO_CV_curve.png"), p_cv, width = 7.2, height = 5.2, dpi = 300)

# Plot coefficient path
# (glmnet path plot is base graphics; save via pdf/png device)
pdf(file.path(OUTDIR, "LASSO_coefficient_path.pdf"), width = 7, height = 6)
plot(cvfit$glmnet.fit, xvar = "lambda", label = FALSE)
abline(v = log(lambda_min), lty = 2)
dev.off()

png(file.path(OUTDIR, "LASSO_coefficient_path.png"), width = 2100, height = 1800, res = 300)
plot(cvfit$glmnet.fit, xvar = "lambda", label = FALSE)
abline(v = log(lambda_min), lty = 2)
dev.off()

message("LASSO selected genes: ", length(lasso_genes))

# -------------------------------
# 2) SVM-RFE (caret::rfe with svmRadial)
# -------------------------------
# rfe needs a control object and a model functions list
ctrl <- rfeControl(
  functions = caretFuncs,
  method = ifelse(RFE_REPEATS > 1, "repeatedcv", "cv"),
  number = RFE_FOLDS,
  repeats = RFE_REPEATS,
  verbose = FALSE,
  returnResamp = "final",
  saveDetails = TRUE
)

# Candidate subset sizes; keep compact and deterministic
p <- ncol(x_scaled)
max_size <- min(MAX_FEATURES, p)
sizes <- unique(c(1:10, seq(12, max_size, by = 2)))
sizes <- sizes[sizes <= max_size]

# TrainControl for internal SVM tuning during rfe
# Use ROC as metric; requires class probabilities
svm_tc <- trainControl(
  method = ifelse(RFE_REPEATS > 1, "repeatedcv", "cv"),
  number = RFE_FOLDS,
  repeats = RFE_REPEATS,
  classProbs = TRUE,
  summaryFunction = twoClassSummary,
  savePredictions = "final"
)

# Define how rfe should fit models (override fit/summary to use svmRadial + ROC)
svmProfile <- caretFuncs
svmProfile$fit <- function(x, y, first, last, ...) {
  caret::train(
    x = x, y = y,
    method = "svmRadial",
    metric = "ROC",
    trControl = svm_tc,
    tuneLength = 5
  )
}
svmProfile$pred <- function(object, x) predict(object, x)
svmProfile$rank <- function(object, x, y) {
  # Variable importance from caret model
  v <- varImp(object)$importance
  v$var <- rownames(v)
  v <- v %>% arrange(desc(Overall))
  v
}

set.seed(SEED)
rfe_res <- rfe(
  x = as.data.frame(x_scaled),
  y = y,
  sizes = sizes,
  rfeControl = ctrl,
  functions = svmProfile,
  metric = "ROC"
)

# Extract selected genes at best subset size
svm_genes <- predictors(rfe_res)
write_tsv(tibble(gene_symbol = svm_genes),
          file.path(OUTDIR, "SVMRFE_selected_genes.tsv"))

# rfe performance table
perf <- rfe_res$results %>% as_tibble()
write_tsv(perf, file.path(OUTDIR, "SVMRFE_performance.tsv"))

# Plot RFE performance
p_rfe <- ggplot(perf, aes(x = Variables, y = ROC)) +
  geom_point(size = 1.4) +
  geom_line() +
  labs(title = "SVM-RFE performance (ROC vs #features)", x = "Number of features", y = "CV ROC") +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(OUTDIR, "SVMRFE_performance.pdf"), p_rfe, width = 7.2, height = 5.2)
ggsave(file.path(OUTDIR, "SVMRFE_performance.png"), p_rfe, width = 7.2, height = 5.2, dpi = 300)

message("SVM-RFE selected genes: ", length(svm_genes))

# -------------------------------
# 3) Intersection
# -------------------------------
hub_genes <- intersect(lasso_genes, svm_genes)
write_tsv(tibble(gene_symbol = hub_genes),
          file.path(OUTDIR, "HubGenes_intersection.tsv"))

# Save a compact summary
sum_df <- tibble(
  method = c("LASSO", "SVM-RFE", "Intersection"),
  n_genes = c(length(lasso_genes), length(svm_genes), length(hub_genes))
)
write_tsv(sum_df, file.path(OUTDIR, "step05_summary.tsv"))

# Also save Venn-like membership table (for plotting later if needed)
all_union <- sort(unique(c(lasso_genes, svm_genes)))
membership <- tibble(
  gene_symbol = all_union,
  in_LASSO = gene_symbol %in% lasso_genes,
  in_SVMRFE = gene_symbol %in% svm_genes
)
write_tsv(membership, file.path(OUTDIR, "Gene_membership_LASSO_SVMRFE.tsv"))

message("\nDone. Step05 outputs in: ", normalizePath(OUTDIR))
message("Key: LASSO_selected_genes.tsv, SVMRFE_selected_genes.tsv, HubGenes_intersection.tsv")
