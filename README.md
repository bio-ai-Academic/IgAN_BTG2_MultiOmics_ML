# IgAN_BTG2_MultiOmics_ML

## Overview
This repository provides a fully reproducible bioinformatics and statistical analysis pipeline for identifying **BTG2** as a diagnostic and immunoregulatory biomarker in **IgA nephropathy (IgAN)**.  
The workflow integrates public transcriptomic datasets, batch effect correction, differential expression analysis, machine learning–based feature selection, immune infiltration profiling, and downstream statistical validation.

The code in this repository corresponds to the analyses described in the associated manuscript and enables reproduction of all main bioinformatics figures and results.

---

## Analysis Pipeline

The pipeline is organized into **eight sequential steps**, each implemented as an independent R script:

1. **GEO data download and preprocessing**  
   `01_GEO_download_and_prepare.R`  
   - Download IgAN-related datasets from GEO  
   - Probe re-annotation and expression matrix preparation  

2. **Training/validation cohort construction and batch effect correction**  
   `02_merge_combat_pca.R`  
   - Dataset merging  
   - ComBat batch effect correction  
   - PCA-based assessment before and after correction  

3. **Differential expression analysis**  
   `03_DEG_limma_plots.R`  
   - limma-based DEG identification  
   - Volcano plot and heatmap visualization  

4. **Functional enrichment analysis**  
   `04_enrichment_GSEA.R`  
   - GO and KEGG enrichment  
   - GSEA analysis using MSigDB gene sets  

5. **Machine learning–based feature selection**  
   `05_ML_LASSO_SVMRFE.R`  
   - LASSO logistic regression  
   - SVM-RFE  
   - Intersection of candidate genes  

6. **Diagnostic performance evaluation**  
   `06_ROC_training_and_validation.R`  
   - ROC curves  
   - AUC and 95% confidence intervals  
   - Validation in independent GEO cohorts  

7. **Immune infiltration analysis**  
   `07_CIBERSORT_LM22_plots.R`  
   - CIBERSORT (LM22) deconvolution  
   - Sample filtering  
   - Violin plots and immune cell interaction visualization  

8. **Gene–immune correlation analysis**  
   `08_GeneImmune_Spearman_BH.R`  
   - Spearman correlation analysis  
   - Multiple testing correction (Benjamini–Hochberg FDR)  

---

## Statistical Analysis (SPSS)

To ensure full reproducibility of statistical tests reported in figure legends (t test, Wilcoxon test, one-way ANOVA with Tukey post hoc test), SPSS-ready input templates and syntax files are provided:

- `IgAN_BTG2_SPSS_templates.zip`

These files allow direct verification of:
- Two-group comparisons (IgAN vs control)
- Multi-group comparisons in animal and in vitro experiments
- Consistency with statistical methods described in the manuscript

---

## Software and Environment

- **R version**: ≥ 4.1.2  
- **Key R packages**:
  - limma
  - sva
  - clusterProfiler
  - glmnet
  - e1071
  - pROC
  - CIBERSORT (LM22)
  - ggplot2, pheatmap, ggpubr

Detailed package versions are specified within each script.

---

## Data Availability

All transcriptomic datasets analyzed in this study are publicly available from the **Gene Expression Omnibus (GEO)**:

- GSE115857  
- GSE116626  
- GSE93798  
- GSE35487  

No raw patient-identifiable data are included in this repository.

---

## Reproducibility

Each script can be executed independently after setting the working directory and required input paths.  
The numerical order of scripts reflects the recommended execution order.

This repository is intended to support:
- Full methodological transparency  
- Independent validation and reuse  
- Peer-review and post-publication reproducibility  

---

## License
This repository is provided for academic and research use only.  
Please cite the associated manuscript if you use or adapt this code.
