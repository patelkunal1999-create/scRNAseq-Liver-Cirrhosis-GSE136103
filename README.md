# scRNAseq Liver Cirrhosis — GSE136103

Personal learning / GitHub portfolio project by Kunal Dushyant Patel. Independent re-analysis, not copied from the original publication.

## Research question
How do immune-cell populations and gene-expression profiles differ between healthy and cirrhotic human liver, with particular attention to macrophage populations associated with fibrosis (including TREM2/CD9)?

## Dataset
GSE136103 (NCBI GEO), human liver CD45-positive samples only for primary comparison:
- Healthy: GSM4041150, GSM4041153, GSM4041155, GSM4041158, GSM4041160
- Cirrhotic: GSM4041161, GSM4041164, GSM4041166, GSM4041168, GSM4041169

Mouse, blood/PBMC and CD45-negative samples excluded from primary comparison. Raw data not stored in repo; download GSE136103_RAW.tar from GEO FTP and extract only the 10 GSMs above (see scripts/submit_GSE136103.sh).

## Methods
Seurat QC (nFeature >200 & <6000, percent.mt <20 — to be justified from QC violins), normalisation, 2000 HVGs, scaling, PCA, CCA integration (Harmony unavailable on HPC), UMAP/clustering (dims 1:30, resolution 0.6), marker identification, marker-validated refined annotation, donor-level proportions, pseudobulk macrophage DE (donor as replicate, not cells).

## Status
27 Dec 2026 complete: 37,241 cells pre-QC, 36,812 after QC, 23 clusters, CCA integration. Macrophage TREM2+ median 1.09% healthy vs 19.65% cirrhotic, CD9+ 5.70 vs 22.39%, double-positive 0.78 vs 9.42% (donor-level). Pseudobulk DE 55 genes padj<0.05. Refined CD8 T 19.82 vs 8.93%. Six macrophage subclusters: large median shifts but none BH-significant at 5v5. Contamination clusters flagged separately. See reports/RESULTS_SUMMARY_27-dec.md.

## Reproduce
1. Download GEO tar into data/ arranged as data/<GSM>/{barcodes,features,matrix}.gz (genes renamed features).
2. Run scripts/GSE136103-CD45-analysis.R, stage2, stage3, stage4 in order.
3. Record sessionInfo, job IDs and logs.

## Limitations
Exploratory, 5 vs 5 donors, batch/confounding possible, donor heterogeneity. Donor-level replication used; cells are not replicates.
