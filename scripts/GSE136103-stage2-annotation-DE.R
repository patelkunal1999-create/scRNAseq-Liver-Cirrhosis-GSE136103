#!/usr/bin/env Rscript
# Stage 2: annotate clusters, macrophage focus, donor-level proportions + pseudobulk DE
suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(dplyr)})
set.seed(42); out <- "results"
obj <- readRDS(file.path(out, "GSE136103-CD45_integrated.rds"))
obj <- JoinLayers(obj, assay="RNA")
DefaultAssay(obj) <- "RNA"
# Rule-based annotation from canonical panel mean expression per cluster (inspect markers to confirm)
panel <- list(
  T_cell=c("CD3D","CD3E","CD8A","CD4","IL7R"),
  NK=c("NKG7","GNLY","KLRD1"),
  B_cell=c("MS4A1","CD79A","CD79B"),
  Plasma=c("MZB1","JCHAIN","IGKC"),
  Macrophage=c("LYZ","CD68","CD163","MARCO","C1QA","APOE","MRC1"),
  Monocyte=c("FCN1","S100A8","S100A9","VCAN"),
  DC=c("FCER1A","CST3","CLEC10A"),
  Endothelial=c("PECAM1","VWF","PLVAP"),
  Fibroblast=c("COL1A1","COL3A1","DCN"))
panel <- lapply(panel, intersect, rownames(obj))
panel <- panel[lengths(panel)>0]
genes <- unique(unlist(panel))
expr <- GetAssayData(obj, assay="RNA", layer="data")[genes,,drop=FALSE]
cl <- as.character(obj$seurat_clusters)
avg <- sapply(sort(unique(cl)), function(k) Matrix::rowMeans(expr[,cl==k,drop=FALSE]))
scores <- sapply(panel, function(g) colMeans(avg[intersect(g, rownames(avg)),,drop=FALSE]))
annot <- data.frame(cluster=rownames(scores), celltype=colnames(scores)[max.col(scores)])
write.csv(cbind(annot, scores), file.path(out,"cluster_annotation_scores.csv"), row.names=FALSE)
obj$celltype <- annot$celltype[match(as.character(obj$seurat_clusters), annot$cluster)]
pdf(file.path(out,"UMAP_celltype.pdf"), width=12, height=5)
print(DimPlot(obj, group.by="celltype", label=TRUE) + DimPlot(obj, group.by="condition")); dev.off()
# TREM2/CD9 macrophage programme by condition (donor-level mean)
mac <- subset(obj, subset=celltype %in% c("Macrophage","Monocyte"))
mac$TREM2pos <- FetchData(mac, "TREM2")[,1] > 0
mac$CD9pos <- FetchData(mac, "CD9")[,1] > 0
donor_mac <- mac@meta.data %>% group_by(donor, condition) %>%
  summarise(mac_cells=n(), pct_TREM2pos=100*mean(TREM2pos), pct_CD9pos=100*mean(CD9pos),
            pct_double=100*mean(TREM2pos & CD9pos), .groups="drop")
write.csv(donor_mac, file.path(out,"macrophage_TREM2_CD9_by_donor.csv"), row.names=FALSE)
# Proportions per donor + Wilcoxon (donor = replicate, n=5 vs 5)
prop <- as.data.frame(table(obj$donor, obj$condition, obj$celltype))
colnames(prop) <- c("donor","condition","celltype","cells")
prop <- prop %>% group_by(donor) %>% mutate(pct=100*cells/sum(cells)) %>% ungroup()
write.csv(prop, file.path(out,"celltype_proportions_by_donor.csv"), row.names=FALSE)
stats <- prop %>% group_by(celltype) %>% summarise(
  healthy_median=median(pct[condition=="Healthy"]),
  cirrhotic_median=median(pct[condition=="Cirrhotic"]),
  p_value=tryCatch(wilcox.test(pct[condition=="Healthy"], pct[condition=="Cirrhotic"])$p.value,
                   error=function(e) NA), .groups="drop")
write.csv(stats, file.path(out,"celltype_proportion_stats.csv"), row.names=FALSE)
pdf(file.path(out,"celltype_proportions.pdf"), width=11, height=5)
print(ggplot(prop, aes(celltype, pct, fill=condition)) + geom_boxplot() +
      geom_jitter(width=.15) + RotatedAxis() + labs(y="% of donor CD45+ cells")); dev.off()
# Pseudobulk DE in macrophages: sum counts per donor, DESeq2 if available else Wilcoxon on CPM
pb <- AggregateExpression(mac, group.by=c("donor","condition"), assays="RNA",
                          return.seurat=FALSE)$RNA
saveRDS(pb, file.path(out,"macrophage_pseudobulk_counts.rds"))
meta <- data.frame(sample=colnames(pb))
meta$condition <- ifelse(grepl("Cirrhotic", meta$sample), "Cirrhotic", "Healthy")
rownames(meta) <- meta$sample
de <- NULL
if (requireNamespace("DESeq2", quietly=TRUE)) {
  keep <- rowSums(pb >= 10) >= 3
  dds <- DESeq2::DESeqDataSetFromMatrix(round(pb[keep,,drop=FALSE]), meta, ~condition)
  dds$condition <- relevel(dds$condition, "Healthy")
  dds <- DESeq2::DESeq(dds)
  de <- as.data.frame(DESeq2::results(dds)); de$gene <- rownames(de)
  de <- de[order(de$padj),]
} else {
  cpm <- t(t(pb) / colSums(pb) * 1e6); h <- meta$condition=="Healthy"
  de <- data.frame(gene=rownames(pb),
    log2FC=log2((rowMeans(cpm[,!h,drop=FALSE])+1)/(rowMeans(cpm[,h,drop=FALSE])+1)),
    p_value=apply(cpm, 1, function(x) tryCatch(wilcox.test(x[h], x[!h])$p.value,
                                               error=function(e) NA)))
  de$padj <- p.adjust(de$p_value, "BH"); de <- de[order(de$padj),]
}
write.csv(de, file.path(out,"macrophage_pseudobulk_DE.csv"), row.names=FALSE)
top <- head(de$gene[!is.na(de$padj)], 20)
pdf(file.path(out,"macrophage_DE_heatmap.pdf"), width=9, height=7)
if (length(top) > 2) print(DoHeatmap(mac, features=top, group.by="condition")); dev.off()
saveRDS(obj, file.path(out,"GSE136103-CD45_annotated.rds"))
writeLines(capture.output(sessionInfo()), file.path(out,"sessionInfo_stage2.txt"))
message("STAGE2 DONE")
