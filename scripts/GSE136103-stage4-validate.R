suppressPackageStartupMessages({library(Seurat);library(DESeq2);library(ggplot2)})
setwd(path.expand("~/scratch/GSE136103-CD45")); dir.create("results",showWarnings=FALSE)
mac<-readRDS("results/macrophage_subclustered.rds"); mac<-JoinLayers(mac,assay="RNA")
# donor x subcluster counts/proportions, TREM2/CD9 per donor-subcluster
md<-mac@meta.data; md$sub<-as.character(Idents(mac))
agg<-aggregate(rep(1,nrow(md)),by=list(donor=md$donor,condition=md$condition,sub=md$sub),sum); names(agg)[4]<-"cells"
tot<-aggregate(cells~donor,agg,sum); names(tot)[2]<-"total"; agg<-merge(agg,tot); agg$pct<-100*agg$cells/agg$total
# zero-fill every donor x subcluster (absent subcluster = 0% for that donor, keeps 5v5)
grid<-merge(unique(md[,c("donor","condition")]),data.frame(sub=unique(md$sub)))
agg<-merge(grid,agg,all.x=TRUE); agg$cells[is.na(agg$cells)]<-0; agg$pct[is.na(agg$pct)]<-0
agg$total<-NULL; agg<-merge(agg,tot); agg<-agg[order(agg$sub,agg$condition,agg$donor),]
write.csv(agg,"results/macrophage_subcluster_donor_proportions.csv",row.names=FALSE)
stats<-do.call(rbind,lapply(split(agg,agg$sub),function(d){h=d$pct[d$condition=="Healthy"];c=d$pct[d$condition=="Cirrhotic"];p=if(all(h==0)&&all(c==0))NA_real_ else wilcox.test(h,c)$p.value;data.frame(sub=d$sub[1],n_healthy=length(h),n_cirrhotic=length(c),healthy_median=median(h),cirrhotic_median=median(c),p=p)}))
stats$padj_BH<-p.adjust(stats$p,"BH"); write.csv(stats,"results/macrophage_subcluster_proportion_stats.csv",row.names=FALSE)
# refined proportion BH
rp<-read.csv("results/celltype_refined_proportion_stats.csv"); rp$padj_BH<-p.adjust(rp$p,"BH"); write.csv(rp,"results/celltype_refined_proportion_stats_BH.csv",row.names=FALSE)
# markers top10
mk<-read.csv("results/macrophage_subcluster_markers.csv"); top<-do.call(rbind,lapply(split(mk,mk$cluster),function(d)head(d[order(-d$avg_log2FC),],10)))
write.csv(top,"results/macrophage_subcluster_top10_markers.csv",row.names=FALSE)
# TREM2/CD9 per subcluster donor
expr<-GetAssayData(mac,assay="RNA",layer="data"); md$TREM2pos<-expr["TREM2",]>0; md$CD9pos<-expr["CD9",]>0; md$DP<-md$TREM2pos&md$CD9pos
tc<-aggregate(cbind(TREM2pos,CD9pos,DP)~donor+condition+sub,md,mean); tc<-merge(grid,tc,all.x=TRUE); write.csv(tc,"results/macrophage_subcluster_TREM2_CD9_donor.csv",row.names=FALSE)
# pseudobulk DE design check: counts donor, DESeq2 condition
pb<-AggregateExpression(mac,group.by=c("donor","condition"),assays="RNA",slot="counts")$RNA
meta<-data.frame(sample=colnames(pb)); meta$condition<-ifelse(grepl("Cirrhotic",meta$sample),"Cirrhotic","Healthy"); meta$condition<-factor(meta$condition,levels=c("Healthy","Cirrhotic"))
keep<-rowSums(pb>=10)>=3; dds<-DESeqDataSetFromMatrix(round(pb[keep,,drop=FALSE]),meta,~condition); dds<-DESeq(dds)
res<-as.data.frame(results(dds,contrast=c("condition","Cirrhotic","Healthy"))); res$gene<-rownames(res); res<-res[order(res$padj),]
write.csv(res,"results/macrophage_pseudobulk_DE_validated.csv",row.names=FALSE)
writeLines(c("design: ~condition","contrast: Cirrhotic vs Healthy","unit: donor pseudobulk (5v5)","filter: count>=10 in >=3 donors"),"results/pseudobulk_design.txt")
pdf("results/macrophage_subcluster_proportions_donor.pdf",width=8,height=5); print(ggplot(agg,aes(sub,pct,colour=condition))+geom_boxplot(outlier.shape=NA)+geom_jitter(width=.15)+theme_bw()+labs(y="% macrophages per donor")); dev.off()
writeLines(capture.output(sessionInfo()),"results/sessionInfo_stage4.txt"); cat("STAGE4 DONE\n")
