#!/usr/bin/env Rscript
# 01_GEO_download_and_prepare.R
# Purpose: Download & prepare GEO expression matrices for IgAN study
# Datasets: GSE115857, GSE116626, GSE93798, GSE35487
# Platform: GPL14951 (as described in manuscript)
# Output: gene-level expression matrices + sample metadata per GSE

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(dplyr)
  library(stringr)
  library(readr)
  library(tibble)
})

# -------------------------------
# Utilities
# -------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx == length(args)) return(default)
  args[idx + 1]
}

OUTDIR <- get_arg("--outdir", "results_step01")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

GSE_LIST <- c("GSE115857", "GSE116626", "GSE93798", "GSE35487")

# GEOquery cache dir (optional but useful)
GEOCACHE <- file.path(OUTDIR, "geo_cache")
dir.create(GEOCACHE, recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)

# Helper: safe write
write_tsv_safely <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(df, path)
}

# Helper: robust feature->gene symbol extraction
# Returns a data.frame with: probe_id, gene_symbol
extract_probe_to_gene <- function(eset, gpl_object = NULL) {
  fdf <- Biobase::fData(eset)
  probe_ids <- rownames(fdf)

  # 1) Try platform annotation table if available (preferred)
  # GEO platform table may contain columns like:
  # "ID", "Gene Symbol", "GENE_SYMBOL", "Gene symbol", etc.
  if (!is.null(gpl_object)) {
    gpl_tbl <- GEOquery::Table(gpl_object)
    # Identify probe ID column
    id_col <- intersect(c("ID", "ID_REF", "Probe_ID", "PROBE_ID"), colnames(gpl_tbl))
    if (length(id_col) == 0) id_col <- colnames(gpl_tbl)[1]
    id_col <- id_col[1]

    # Identify gene symbol column candidates
    sym_candidates <- intersect(
      c("Gene Symbol", "Gene symbol", "GENE_SYMBOL", "Symbol", "SYMBOL", "gene_symbol"),
      colnames(gpl_tbl)
    )

    if (length(sym_candidates) > 0) {
      sym_col <- sym_candidates[1]
      map_tbl <- gpl_tbl %>%
        dplyr::select(probe_id = all_of(id_col), gene_symbol_raw = all_of(sym_col)) %>%
        dplyr::filter(!is.na(probe_id)) %>%
        dplyr::mutate(probe_id = as.character(probe_id),
                      gene_symbol_raw = as.character(gene_symbol_raw)) %>%
        dplyr::distinct(probe_id, .keep_all = TRUE)

      # Merge to keep only probes present in expression
      map_tbl <- map_tbl %>% dplyr::filter(probe_id %in% probe_ids)
      if (nrow(map_tbl) > 0) {
        return(map_tbl %>% dplyr::transmute(probe_id, gene_symbol = gene_symbol_raw))
      }
    }
  }

  # 2) Try ExpressionSet fData columns
  # Common fields: "Gene.symbol", "Gene Symbol", "GENE_SYMBOL", "Symbol"
  f_candidates <- intersect(
    c("Gene.symbol", "Gene Symbol", "GENE_SYMBOL", "Symbol", "SYMBOL", "gene_symbol"),
    colnames(fdf)
  )
  if (length(f_candidates) > 0) {
    sym_col <- f_candidates[1]
    return(tibble(
      probe_id = probe_ids,
      gene_symbol = as.character(fdf[[sym_col]])
    ))
  }

  # 3) Try "gene_assignment" (GPL SOFT style), parse symbol from it
  # Many GPL tables encode "Gene Symbol // Gene Title // ..." or similar
  if ("gene_assignment" %in% colnames(fdf)) {
    raw <- as.character(fdf$gene_assignment)
    # Extract first token before " // " or " /// " or " //"
    sym <- raw %>%
      str_replace_all("\r|\n", " ") %>%
      str_split(pattern = " /// | // |;|,", simplify = FALSE) %>%
      vapply(function(x) {
        x1 <- trimws(x[1])
        if (is.na(x1) || x1 == "") NA_character_ else x1
      }, character(1))
    return(tibble(probe_id = probe_ids, gene_symbol = sym))
  }

  stop("Cannot determine gene symbols from platform annotation or fData. Please provide GPL annotation or update extraction rules.")
}

# Helper: clean gene symbols, remove multi-mapping probes, collapse probes->gene by mean
probe_to_gene_collapse <- function(expr_mat, probe2gene_df) {
  stopifnot(all(rownames(expr_mat) %in% probe2gene_df$probe_id))

  df <- probe2gene_df %>%
    dplyr::mutate(
      gene_symbol = as.character(gene_symbol),
      gene_symbol = str_trim(gene_symbol)
    ) %>%
    dplyr::filter(!is.na(gene_symbol), gene_symbol != "", gene_symbol != "---")

  # Remove probes mapping to multiple genes
  # Criteria: contains delimiter like "///", ";", "," or " //"
  df <- df %>%
    dplyr::filter(!str_detect(gene_symbol, "///|;|,|\\s//\\s|\\s/\\s"))

  # Keep only probes present in expression
  df <- df %>% dplyr::filter(probe_id %in% rownames(expr_mat))

  if (nrow(df) == 0) stop("No valid probe->gene mappings left after cleaning.")

  # Subset expression to mapped probes
  expr_sub <- expr_mat[df$probe_id, , drop = FALSE]

  # Collapse probes by gene symbol (mean across probes)
  # Use rowsum for efficiency: rowsum sums, we then divide by counts
  gene <- df$gene_symbol
  sums <- rowsum(expr_sub, group = gene, reorder = FALSE)
  counts <- table(gene)[rownames(sums)]
  gene_expr <- sweep(sums, 1, as.numeric(counts), "/")

  gene_expr
}

# Helper: load GSE, return list(eset, expr, pheno, gpl)
load_gse <- function(gse_id, gpl = TRUE, destdir = NULL) {
  message("Downloading/Loading: ", gse_id)
  gse_obj <- GEOquery::getGEO(gse_id, GSEMatrix = TRUE, getGPL = gpl, destdir = destdir)
  # getGEO may return a list of ExpressionSets; pick the one with most samples
  if (is.list(gse_obj)) {
    sizes <- vapply(gse_obj, function(x) ncol(exprs(x)), numeric(1))
    eset <- gse_obj[[which.max(sizes)]]
  } else {
    eset <- gse_obj
  }
  expr <- Biobase::exprs(eset)
  pheno <- Biobase::pData(eset)

  gpl_obj <- NULL
  if (gpl) {
    # Try to get platform ID from annotation
    gpl_id <- annotation(eset)
    if (!is.null(gpl_id) && !is.na(gpl_id) && gpl_id != "") {
      message("  Platform detected: ", gpl_id)
      gpl_obj <- tryCatch(GEOquery::getGEO(gpl_id, destdir = destdir), error = function(e) NULL)
    }
  }

  list(eset = eset, expr = expr, pheno = pheno, gpl = gpl_obj)
}

# -------------------------------
# Main workflow per GSE
# -------------------------------
summary_list <- list()

for (gse_id in GSE_LIST) {
  obj <- load_gse(gse_id, gpl = TRUE, destdir = GEOCACHE)

  expr <- obj$expr
  pheno <- obj$pheno
  eset <- obj$eset
  gpl_obj <- obj$gpl

  message("  Expression dim (probe x sample): ", nrow(expr), " x ", ncol(expr))

  # Ensure numeric matrix
  expr <- as.matrix(expr)
  storage.mode(expr) <- "double"

  # Probe -> Gene mapping
  p2g <- extract_probe_to_gene(eset, gpl_object = gpl_obj)

  # Keep only probes present in expr
  p2g <- p2g %>%
    dplyr::mutate(probe_id = as.character(probe_id)) %>%
    dplyr::filter(probe_id %in% rownames(expr))

  # Collapse to gene-level
  gene_expr <- probe_to_gene_collapse(expr, p2g)
  message("  Gene-level dim (gene x sample): ", nrow(gene_expr), " x ", ncol(gene_expr))

  # Align pheno rownames with sample names
  # GEO usually uses GSM IDs as rownames(pData)
  # Ensure consistent column names
  sample_ids <- colnames(gene_expr)
  if (!all(sample_ids %in% rownames(pheno))) {
    # Try match by 'geo_accession' column if present
    if ("geo_accession" %in% colnames(pheno) && all(sample_ids %in% pheno$geo_accession)) {
      rownames(pheno) <- pheno$geo_accession
    }
  }
  pheno_aligned <- pheno[sample_ids, , drop = FALSE]

  # Save outputs
  out_prefix <- file.path(OUTDIR, gse_id)

  # Expression matrix
  gene_expr_df <- as.data.frame(gene_expr) %>%
    tibble::rownames_to_column("gene_symbol")
  write_tsv_safely(gene_expr_df, paste0(out_prefix, "_gene_expression.tsv"))

  # Pheno/metadata
  pheno_df <- pheno_aligned %>%
    as.data.frame() %>%
    tibble::rownames_to_column("sample_id")
  write_tsv_safely(pheno_df, paste0(out_prefix, "_sample_metadata.tsv"))

  # Mapping table (after cleaning & filtering, but before collapsing)
  # Recompute cleaned mapping for record
  p2g_clean <- p2g %>%
    dplyr::mutate(gene_symbol = str_trim(as.character(gene_symbol))) %>%
    dplyr::filter(!is.na(gene_symbol), gene_symbol != "", gene_symbol != "---") %>%
    dplyr::filter(!str_detect(gene_symbol, "///|;|,|\\s//\\s|\\s/\\s"))
  write_tsv_safely(p2g_clean, paste0(out_prefix, "_probe_to_gene.tsv"))

  # Minimal summary
  summary_list[[gse_id]] <- tibble(
    gse = gse_id,
    platform_detected = annotation(eset),
    n_probe = nrow(expr),
    n_sample = ncol(expr),
    n_gene = nrow(gene_expr),
    saved_expression = paste0(gse_id, "_gene_expression.tsv"),
    saved_metadata = paste0(gse_id, "_sample_metadata.tsv")
  )

  message("  Saved: ", out_prefix, "_gene_expression.tsv")
}

summary_df <- bind_rows(summary_list)
write_tsv_safely(summary_df, file.path(OUTDIR, "step01_summary.tsv"))

message("\nDone. Outputs in: ", normalizePath(OUTDIR))
message("Key files: step01_summary.tsv + each *_gene_expression.tsv and *_sample_metadata.tsv")
