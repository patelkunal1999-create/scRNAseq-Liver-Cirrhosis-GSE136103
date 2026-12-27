# GSE136103 results summary — 27 Dec 2026
Jobs 156144 + 156150 COMPLETED. 10 CD45+ donors (5 healthy, 5 cirrhotic), 37,241 cells pre-QC, 36,812 after QC (nFeature 200-6000, mt<20), 23 clusters res0.6 CCA integration.
Macrophage cluster 9: TREM2+ median healthy 1.09% vs cirrhotic 19.65% p=0.032; CD9+ 5.70 vs 22.39 p=0.0079; double+ 0.78 vs 9.42 p=0.032 (donor Wilcoxon n=5v5).
Pseudobulk DESeq2 macrophage: 55 genes padj<0.05 (40 up, 15 down cirrhotic). Top FN1 log2FC 5.09 padj 6.4e-9, NUPR1 3.04, PLTP 2.70.
Corrected proportions (donor medians): NK 52.1 healthy vs 28.0 cirrhotic p=0.056; Endothelial 0.50 vs 9.46 p=0.016; Fibroblast 0.12 vs 1.74 p=0.032; DC 6.93 vs 14.12 p=0.095; Macrophage 3.73 vs 3.79 p=0.84.
WARNINGS: original celltype_proportion_stats.csv medians/p wrong (zero-expanded donor-condition rows). Rule annotation questionable: cluster10 cholangiocyte-like labelled DC, 13 T-like Plasma, 17 pDC Plasma, 18 mast DC, 8/21 endothelial +16 fibroblast in CD45+ sort = contamination/doublets to flag, not immune expansion. Refine annotation from markers before report/GitHub. Heatmap 8 genes omitted scale.data.
Next: stage3 refined annotation, corrected stats, macrophage subcluster TREM2/CD9, pathway, publication figures, portfolio update.
