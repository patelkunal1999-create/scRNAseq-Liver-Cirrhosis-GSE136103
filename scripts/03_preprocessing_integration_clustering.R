#!/usr/bin/env Rscript
# GSE136103 human liver CD45+ : healthy vs cirrhotic, macrophage focus
# Kunal Patel, Aston MSc Genomic Analysis Report. Run via SLURM, see submit script.
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(ggplot2); library(dplyr)})
set.seed(42)
out <- "results"; dir.create(out, showWarnings=FALSE, recursive=TRUE)
samples <- data.frame(
  gsm=c("GSM4041150","GSM4041153","GSM4041155","GSM4041158","GSM4041160",
        "GSM4041161","GSM4041164","GSM4041166","GSM4041168","GSM4041169"),
  condition=rep(c("Healthy","Cirrhotic"), each=5), stringsAsFactors=FALSE)
# GEO processed files are downloaded by the SLURM script into data/<GSM>/ (matrix/barcodes/features)
objs <- list(); qc_rows <- list()
for (i in seq_len(nrow(samples))) {
  g <- samples$gsm[i]; d <- file.path("data", g)
  counts <- Read10X(d)
  o <- CreateSeuratObject(counts, project=g, min.cells=3, min.features=200)
  o$gsm <- g; o$condition <- samples$condition[i]; o$donor <- g
  o[["percent.mt"]] <- PercentageFeatureSet(o, pattern="^MT-")
  qc_rows[[g]] <- data.frame(gsm=g, condition=samples$condition[i], cells=ncol(o),
    median_genes=median(o$nFeature_RNA), median_umis=median(o$nCount_RNA),
    median_pct_mt=median(o$percent.mt))
  objs[[g]] <- o
}
qc <- do.call(rbind, qc_rows); write.csv(qc, file.path(out,"sample_QC_summary.csv"), row.names=FALSE)
merged <- merge(objs[[1]], objs[-1], add.cell.ids=samples$gsm)
pdf(file.path(out,"QC_violin_prefilter.pdf"), width=12, height=5)
print(VlnPlot(merged, c("nFeature_RNA","nCount_RNA","percent.mt"), group.by="gsm", pt.size=0))
dev.off()
# Consistent QC: 200-6000 genes, <20% mito (recorded; inspect violin before finalising in report)
merged <- subset(merged, subset=nFeature_RNA>200 & nFeature_RNA<6000 & percent.mt<20)
write.csv(as.data.frame(table(merged$gsm, merged$condition)),
          file.path(out,"cells_after_QC.csv"), row.names=FALSE)
# Normalise / HVG / scale / PCA per sample, then integrate (Seurat v5: IntegrateLayers; v4 fallback anchors)
merged <- NormalizeData(merged); merged <- FindVariableFeatures(merged, nfeatures=2000)
merged <- ScaleData(merged); merged <- RunPCA(merged, npcs=50)
integrated <- tryCatch({
  x <- IntegrateLayers(merged, method=HarmonyIntegration, orig.reduction="pca",
                       new.reduction="harmony", verbose=FALSE); x
}, error=function(e) {
  message("Harmony unavailable, using CCA anchors: ", conditionMessage(e))
  lst <- SplitObject(merged, split.by="gsm")
  lst <- lapply(lst, function(x) FindVariableFeatures(NormalizeData(x), nfeatures=2000))
  feats <- SelectIntegrationFeatures(lst)
  anchors <- FindIntegrationAnchors(lst, anchor.features=feats)
  IntegrateData(anchors)
})
saveRDS(integrated, file.path(out,"checkpoint_integrated.rds"))
if ("harmony" %in% Reductions(integrated)) { red <- "harmony" } else {
  DefaultAssay(integrated) <- "integrated"
  integrated <- ScaleData(integrated, verbose=FALSE)
  integrated <- RunPCA(integrated, npcs=50, verbose=FALSE)
  red <- "pca"
}
integrated <- RunUMAP(integrated, reduction=red, dims=1:30)
integrated <- FindNeighbors(integrated, reduction=red, dims=1:30)
integrated <- FindClusters(integrated, resolution=0.6)
pdf(file.path(out,"UMAP_condition_cluster.pdf"), width=12, height=5)
print(DimPlot(integrated, group.by="condition") + DimPlot(integrated, label=TRUE))
dev.off()
markers <- FindAllMarkers(integrated, only.pos=TRUE, min.pct=0.25, logfc.threshold=0.25)
write.csv(markers, file.path(out,"cluster_markers.csv"), row.names=FALSE)
panel <- c("PTPRC","CD3D","CD8A","CD4","NKG7","GNLY","MS4A1","CD79A","LYZ","CD68","CD163",
           "MARCO","TREM2","CD9","SPP1","FCN1","S100A8","C1QA","APOE","MRC1")
panel <- intersect(panel, rownames(integrated))
pdf(file.path(out,"marker_DotPlot.pdf"), width=12, height=6)
print(DotPlot(integrated, features=panel) + RotatedAxis()); dev.off()
pdf(file.path(out,"TREM2_CD9_FeaturePlot.pdf"), width=10, height=5)
print(FeaturePlot(integrated, c("TREM2","CD9","MARCO","SPP1"))); dev.off()
saveRDS(integrated, file.path(out,"GSE136103-CD45_integrated.rds"))
# Cell proportions per donor (donor = replicate)
prop <- as.data.frame(table(integrated$donor, integrated$condition, integrated$seurat_clusters))
colnames(prop) <- c("donor","condition","cluster","cells")
prop <- prop %>% group_by(donor) %>% mutate(pct=100*cells/sum(cells)) %>% ungroup()
write.csv(prop, file.path(out,"cell_proportions_by_donor.csv"), row.names=FALSE)
pdf(file.path(out,"cell_proportions.pdf"), width=10, height=5)
print(ggplot(prop, aes(cluster, pct, fill=condition)) + geom_boxplot() + geom_jitter(width=.15) +
      labs(y="% of donor CD45+ cells")); dev.off()
# Pseudobulk DE: aggregate counts by donor x cluster, DESeq2 if available else edgeR-style Wilcoxon on CPM
# Macrophage clusters are identified from markers panel in the report; script exports all-cluster pseudobulk
pb <- AggregateExpression(integrated, group.by=c("donor","condition","seurat_clusters"),
                          assays="RNA", return.seurat=FALSE)$RNA
saveRDS(pb, file.path(out,"pseudobulk_counts.rds"))
writeLines(capture.output(sessionInfo()), file.path(out,"sessionInfo.txt"))
message("DONE")
