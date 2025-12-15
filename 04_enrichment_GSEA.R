#!/usr/bin/env Rscript
# 04_enrichment_GSEA.R
# Purpose: GO/KEGG enrichment + GSEA (MSigDB c2.cp.kegg) for IgAN study
# Input: Step03 DEG_table_all.tsv (should include gene_symbol + logFC/log2FC)
# Output: enrichment tables + plots

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(msigdbr)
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

INDIR  <- get_arg("--indir", "results_step03")
OUTDIR <- get_arg("--outdir", "results_step04")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

deg_file <- get_arg("--deg", file.path(INDIR, "DEG_table_all.tsv"))

# manuscript thresholds for reporting (not required for enrichment, but useful)
FDR_DEG <- as.numeric(get_arg("--deg_fdr", "0.05"))
LOGFC_DEG <- as.numeric(get_arg("--deg_logfc", "1"))

# GSEA significance thresholds as described
GSEA_FDR <- as.numeric(get_arg("--gsea_fdr", "0.25"))
GSEA_PADJ <- as.numeric(get_arg("--gsea_padj", "0.05"))

set.seed(20251215)

# -------------------------------
# Load DEG table
# -------------------------------
if (!file.exists(deg_file)) stop("Missing DEG table: ", deg_file)
deg <- readr::read_tsv(deg_file, show_col_types = FALSE)

if (!("gene_symbol" %in% colnames(deg))) stop("DEG table must contain 'gene_symbol'.")
if (!any(c("log2FC", "logFC") %in% colnames(deg))) stop("DEG table must contain 'log2FC' or 'logFC'.")

# unify logFC column name
if (!("log2FC" %in% colnames(deg)) && ("logFC" %in% colnames(deg))) {
  deg <- deg %>% mutate(log2FC = logFC)
}

# "All detected genes on platform" as background: all genes present in DEG table
all_symbols <- deg$gene_symbol %>%
  as.character() %>%
  str_trim() %>%
  unique()

# DEGs for ORA (over-representation analysis)
deg_sig_symbols <- deg %>%
  filter(!is.na(log2FC)) %>%
  filter(!is.na(adj.P.Val) | !is.na(FDR) | !is.na(`adj.P.Val`)) %>%
  mutate(FDR_use = ifelse("FDR" %in% colnames(.), FDR, adj.P.Val)) %>%
  filter(FDR_use < FDR_DEG, abs(log2FC) > LOGFC_DEG) %>%
  pull(gene_symbol) %>%
  as.character() %>%
  str_trim() %>%
  unique()

if (length(deg_sig_symbols) < 10) {
  warning("Significant DEG set is small (", length(deg_sig_symbols),
          "). Enrichment may be unstable. Proceeding anyway.")
}

# -------------------------------
# ID conversion: SYMBOL -> ENTREZID
# -------------------------------
# Use bitr for deterministic mapping
bg_map <- clusterProfiler::bitr(
  all_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db
) %>% distinct(SYMBOL, .keep_all = TRUE)

deg_map <- clusterProfiler::bitr(
  deg_sig_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db
) %>% distinct(SYMBOL, .keep_all = TRUE)

bg_entrez <- unique(bg_map$ENTREZID)
deg_entrez <- unique(deg_map$ENTREZID)

if (length(bg_entrez) < 1000) warning("Background ENTREZ set is small (", length(bg_entrez), ").")
if (length(deg_entrez) < 10) warning("DEG ENTREZ set is small (", length(deg_entrez), ").")

# Save mapping
write_tsv(bg_map, file.path(OUTDIR, "SYMBOL_to_ENTREZ_background.tsv"))
write_tsv(deg_map, file.path(OUTDIR, "SYMBOL_to_ENTREZ_DEG.tsv"))

# -------------------------------
# GO enrichment (BP/CC/MF)
# -------------------------------
run_go <- function(ont) {
  enrichGO(
    gene          = deg_entrez,
    universe      = bg_entrez,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
}

ego_bp <- run_go("BP")
ego_cc <- run_go("CC")
ego_mf <- run_go("MF")

# Save GO tables
save_enrich_table <- function(res, name) {
  if (is.null(res) || nrow(as.data.frame(res)) == 0) {
    write_tsv(tibble(note = "No significant terms."), file.path(OUTDIR, paste0(name, ".tsv")))
    return(invisible(NULL))
  }
  write_tsv(as.data.frame(res), file.path(OUTDIR, paste0(name, ".tsv")))
}

save_enrich_table(ego_bp, "GO_BP_enrich")
save_enrich_table(ego_cc, "GO_CC_enrich")
save_enrich_table(ego_mf, "GO_MF_enrich")

# GO plots
plot_go <- function(res, prefix, title) {
  if (is.null(res) || nrow(as.data.frame(res)) == 0) return(invisible(NULL))
  p1 <- dotplot(res, showCategory = 15) + ggtitle(title) + theme_bw(base_size = 12)
  ggsave(file.path(OUTDIR, paste0(prefix, "_dotplot.pdf")), p1, width = 9, height = 6)
  ggsave(file.path(OUTDIR, paste0(prefix, "_dotplot.png")), p1, width = 9, height = 6, dpi = 300)

  p2 <- barplot(res, showCategory = 15) + ggtitle(title) + theme_bw(base_size = 12)
  ggsave(file.path(OUTDIR, paste0(prefix, "_barplot.pdf")), p2, width = 9, height = 6)
  ggsave(file.path(OUTDIR, paste0(prefix, "_barplot.png")), p2, width = 9, height = 6, dpi = 300)
}

plot_go(ego_bp, "GO_BP", "GO Biological Process enrichment")
plot_go(ego_cc, "GO_CC", "GO Cellular Component enrichment")
plot_go(ego_mf, "GO_MF", "GO Molecular Function enrichment")

# -------------------------------
# KEGG enrichment
# -------------------------------
ekegg <- enrichKEGG(
  gene          = deg_entrez,
  universe      = bg_entrez,
  organism      = "hsa",
  keyType       = "kegg",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05
)

# Convert KEGG IDs to readable symbols when possible
if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
  ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
}

save_enrich_table(ekegg, "KEGG_enrich")
if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
  pk <- dotplot(ekegg, showCategory = 15) + ggtitle("KEGG pathway enrichment") + theme_bw(base_size = 12)
  ggsave(file.path(OUTDIR, "KEGG_dotplot.pdf"), pk, width = 9, height = 6)
  ggsave(file.path(OUTDIR, "KEGG_dotplot.png"), pk, width = 9, height = 6, dpi = 300)
}

# -------------------------------
# GSEA (MSigDB c2.cp.kegg)
# -------------------------------
# Build ranked list: named numeric vector (ENTREZID -> log2FC), sorted decreasing
rank_df <- deg %>%
  select(gene_symbol, log2FC) %>%
  mutate(gene_symbol = str_trim(as.character(gene_symbol))) %>%
  filter(!is.na(gene_symbol), gene_symbol != "", !is.na(log2FC)) %>%
  left_join(bg_map %>% select(SYMBOL, ENTREZID), by = c("gene_symbol" = "SYMBOL")) %>%
  filter(!is.na(ENTREZID)) %>%
  group_by(ENTREZID) %>%
  summarise(log2FC = mean(log2FC), .groups = "drop")

geneList <- rank_df$log2FC
names(geneList) <- rank_df$ENTREZID
geneList <- sort(geneList, decreasing = TRUE)

# MSigDB: KEGG curated gene sets (c2.cp.kegg)
msig_kegg <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG") %>%
  select(gs_name, entrez_gene)

TERM2GENE <- msig_kegg %>% distinct(gs_name, entrez_gene)

gsea_res <- clusterProfiler::GSEA(
  geneList     = geneList,
  TERM2GENE    = TERM2GENE,
  pAdjustMethod= "BH",
  minGSSize    = 10,
  maxGSSize    = 500,
  verbose      = FALSE
)

# Save full GSEA table
if (is.null(gsea_res) || nrow(as.data.frame(gsea_res)) == 0) {
  write_tsv(tibble(note = "No significant GSEA terms."), file.path(OUTDIR, "GSEA_KEGG_MSigDB.tsv"))
} else {
  gsea_tbl <- as.data.frame(gsea_res)
  write_tsv(gsea_tbl, file.path(OUTDIR, "GSEA_KEGG_MSigDB.tsv"))

  # Filter per manuscript-style thresholds: FDR<0.25 & p.adjust<0.05
  gsea_sig <- gsea_tbl %>%
    filter(qvalues < GSEA_FDR, p.adjust < GSEA_PADJ) %>%
    arrange(qvalues, p.adjust, desc(abs(NES)))
  write_tsv(gsea_sig, file.path(OUTDIR, "GSEA_KEGG_MSigDB_significant.tsv"))

  # Plots
  p_dot <- dotplot(gsea_res, showCategory = 20) + ggtitle("GSEA (MSigDB C2:CP:KEGG)") + theme_bw(base_size = 12)
  ggsave(file.path(OUTDIR, "GSEA_dotplot.pdf"), p_dot, width = 10, height = 6)
  ggsave(file.path(OUTDIR, "GSEA_dotplot.png"), p_dot, width = 10, height = 6, dpi = 300)

  p_ridge <- ridgeplot(gsea_res, showCategory = 20) + ggtitle("GSEA ridgeplot (MSigDB C2:CP:KEGG)") + theme_bw(base_size = 12)
  ggsave(file.path(OUTDIR, "GSEA_ridgeplot.pdf"), p_ridge, width = 10, height = 7)
  ggsave(file.path(OUTDIR, "GSEA_ridgeplot.png"), p_ridge, width = 10, height = 7, dpi = 300)

  # Save enrichment curve plots for top pathways (top 6 by qvalues)
  top_ids <- gsea_sig %>% slice_head(n = 6) %>% pull(ID)
  if (length(top_ids) > 0) {
    pdf(file.path(OUTDIR, "GSEA_enrichment_curves_top6.pdf"), width = 9, height = 5.5)
    for (pid in top_ids) {
      print(gseaplot2(gsea_res, geneSetID = pid, title = pid))
    }
    dev.off()
  }
}

# -------------------------------
# Summaries
# -------------------------------
summ <- tibble(
  n_background_symbols = length(all_symbols),
  n_background_entrez  = length(bg_entrez),
  n_deg_symbols        = length(deg_sig_symbols),
  n_deg_entrez         = length(deg_entrez),
  go_bp_terms          = ifelse(is.null(ego_bp), 0, nrow(as.data.frame(ego_bp))),
  go_cc_terms          = ifelse(is.null(ego_cc), 0, nrow(as.data.frame(ego_cc))),
  go_mf_terms          = ifelse(is.null(ego_mf), 0, nrow(as.data.frame(ego_mf))),
  kegg_terms           = ifelse(is.null(ekegg), 0, nrow(as.data.frame(ekegg))),
  gsea_terms           = ifelse(is.null(gsea_res), 0, nrow(as.data.frame(gsea_res)))
)

write_tsv(summ, file.path(OUTDIR, "step04_summary.tsv"))
message("Done. Step04 outputs in: ", normalizePath(OUTDIR))
