

#setwd("D:/scRNA-Seq/linwei/ModuleGenes/HuangPeng/")

# load raw matrix and merge data
HP2_seurat_ <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/Peng_Human_2020etal/GSE150774_RAW/HP2_filtered_gene_bc_matrices")
HP2_seurat <- CreateSeuratObject(counts = HP2_seurat_, project = "HP2", min.cells = 1, min.features = 1)
HP2_seurat[["percent.mt"]] <- PercentageFeatureSet(HP2_seurat, pattern = "^MT")
Vinplot_HP2_seurat <- VlnPlot(HP2_seurat, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(HP2_seurat, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(HP2_seurat, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_HP2_seurat <- plot1 + plot2
HP2_seurat <- subset(HP2_seurat, subset = nFeature_RNA > 200 & percent.mt < 7.5 & nFeature_RNA < 3000 & nCount_RNA > 500)

HP3_seurat_ <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/Peng_Human_2020etal/GSE150774_RAW/HP3_filtered_gene_bc_matrices")
HP3_seurat <- CreateSeuratObject(counts = HP3_seurat_, project = "HP3", min.cells = 1, min.features = 1)
HP3_seurat[["percent.mt"]] <- PercentageFeatureSet(HP3_seurat, pattern = "^MT")
Vinplot_HP3_seurat <- VlnPlot(HP3_seurat, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(HP3_seurat, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(HP3_seurat, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_HP3_seurat <- plot1 + plot2
HP3_seurat <- subset(HP3_seurat, subset = nFeature_RNA > 200 & percent.mt < 7.5 & nFeature_RNA < 3000 & nCount_RNA > 500)

HP4_seurat_ <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/Peng_Human_2020etal/GSE150774_RAW/HP4_filtered_gene_bc_matrices")
HP4_seurat <- CreateSeuratObject(counts = HP2_seurat_, project = "HP4", min.cells = 1, min.features = 1)
HP4_seurat[["percent.mt"]] <- PercentageFeatureSet(HP4_seurat, pattern = "^MT")
Vinplot_HP4_seurat <- VlnPlot(HP4_seurat, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(HP4_seurat, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(HP4_seurat, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_HP4_seurat <- plot1 + plot2
HP4_seurat <- subset(HP4_seurat, subset = nFeature_RNA > 200 & percent.mt < 7.5 & nFeature_RNA < 3000 & nCount_RNA > 500)

# Cell type identification 

markers=read.delim("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/Peng_Human_2020etal/ScienceDirect_files_11May2023_20-08-09.506/1-s2.0-S0006497120356032-mmc3.txt",header=T,sep="\t",stringsAsFactors = F)
selected_markers=data.frame()
#select expressed genes and prepare proportion of gene expressing
for(s in colnames(markers)){
  stage=s
  select_markers=intersect(markers[,stage],rownames(HP2_seurat@assays$RNA@meta.features))
  select_markers
  for(i in 1:length(select_markers)){
    tmp_markers=data.frame(stage=stage,Gene=select_markers[i],count=sum(HP2_seurat@assays$RNA@meta.feature[select_markers[i],]>0),rate=sum(HP2_seurat@assays$RNA@meta.feature[select_markers[i],]>0)/dim(HP2_seurat@assays$RNA@meta.feature)[2])
    selected_markers=rbind(selected_markers,tmp_markers)
  }
}
write.table(selected_markers,paste0("HP2/HP2.","topMarkersForEachStage.Blood.selected_markers.txt"),sep="\t",row.names = F)

sigGenes.proerythroblast=selected_markers[selected_markers$stage=="proE"  & selected_markers$rate>0,"Gene"]
sigGenes.basophilic=selected_markers[selected_markers$stage=="basoE"  & selected_markers$rate>0,"Gene"]
sigGenes.polychromatic=selected_markers[selected_markers$stage=="polyE"  & selected_markers$rate>0,"Gene"]
sigGenes.orthochromatic=selected_markers[selected_markers$stage=="orthoE"  & selected_markers$rate>0,"Gene"]
modulegenes<- sigGenes.proerythroblast
modulegenes<- list(intersect(rownames(seurat@raw.data), modulegenes))
seurat <- AddModuleScore(seurat, genes.list = modulegenes, enrich.name = "HP2.proerythroblast")
modulegenes<- sigGenes.basophilic
modulegenes<- list(intersect(rownames(seurat@raw.data), modulegenes))
seurat <- AddModuleScore(seurat, genes.list = modulegenes, enrich.name = "HP2.basophilic")
modulegenes<- sigGenes.polychromatic
modulegenes<- list(intersect(rownames(seurat@raw.data), modulegenes))
seurat <- AddModuleScore(seurat, genes.list = modulegenes, enrich.name = "HP2.polychromatic")
modulegenes<- sigGenes.orthochromatic
modulegenes<- list(intersect(rownames(seurat@raw.data), modulegenes))
seurat <- AddModuleScore(seurat, genes.list = modulegenes, enrich.name = "HP2.orthochromatic")
FeaturePlot(seurat, cols.use = c("yellow", "red"), reduction.use = "tsne"
            , features.plot =c("HP2.proerythroblast1","HP2.basophilic1","HP2.polychromatic1",'HP2.orthochromatic1')
            , pt.size = 0.5, no.legend = F, max.cutoff = NA, dark.theme = T,nCol = 2)

#define cells of each stage
seurat=FindClusters(seurat,reduction.type="pca",dims.use=1:12,resolution=1.2,print.output=0,force.recalc=T)
TSNEPlot(seurat,do.label = T)
uc_id<- as.vector(seurat@ident)
plb<-uc_id
plb[uc_id %in% c(4,5)]<-'basoE'
plb[uc_id %in% c(2,3,10)]<-'polyE'
plb[uc_id %in% c(0,1,6,7,8,9)]<-'orthoE'
clust_info<- data.frame(putative_stage=plb, row.names = seurat@cell.names,stringsAsFactors = F)
seurat<- AddMetaData(seurat, metadata =clust_info,col.name = "putative_stage")

proE_cells=FeaturePlot(seurat,cols.use=c("yellow","red"),reduction.use="tsne",features.plot="HP2.proerythroblast1",do.identify = T,dark.theme =T)
seurat@meta.data[rownames(seurat@meta.data) %in% proE_cells,"putative_stage"]<-"proE" #28 cells

table(seurat@meta.data$putative_stage)
sum(table(seurat@meta.data$putative_stage))
dim(seurat@meta.data)
HP2_cell_summary=table(seurat@meta.data$putative_stage)
TSNEPlot(seurat,group.by="putative_stage",colors.use = c("orange","purple","blue","red"),pt.size = 0.5
         ,plot.order=c("orthoE","polyE","basoE","proE"),do.label=T,label.size = 8,no.legend=F)
save(seurat,file="HP2/h2_seurat.rdata")







#load("HP2/h2_seurat.rdata")
#HP2_seurat=seurat
#load("HP3/h3_seurat.rdata")
#HP3_seurat=seurat
#load("HP4/h4_seurat.rdata")
#HP4_seurat=seurat
HP2_seurat@meta.data$orig.ident="HP2"
HP2_seurat=RenameCells(HP2_seurat,add.cell.id="HP2")
HP3_seurat@meta.data$orig.ident="HP3"
HP3_seurat=RenameCells(HP3_seurat,add.cell.id="HP3")
HP4_seurat@meta.data$orig.ident="HP4"
HP4_seurat=RenameCells(HP4_seurat,add.cell.id="HP4")

HP23_seurat=merge(HP2_seurat,HP3_seurat)
HP234_seurat=merge(HP23_seurat,HP4_seurat)
rm(HP2_seurat,HP3_seurat,HP4_seurat,HP23_seurat)

#. percent .mt , nFeature_RNA, nCount_RNA
VlnPlot(HP234_seurat,features.plot=c("percent.mito","nGene","nUMI"),nCol=3,group.by="putative_stage",do.sort=T,point.size.use=0.3)
VlnPlot(HP234_seurat,features.plot=c("percent.mito","nGene","nUMI"),nCol=3,group.by="orig.ident",do.sort=T,point.size.use=0.3)

HP234_seurat=NormalizeData(HP234_seurat,normalization.method="LogNormalize",scale.factor=10000,display.progress=T)
HP234_seurat=FindVariableGenes(HP234_seurat,mean.function=ExpMean,dispersion.function=LogVMR,
                        x.low.cutoff=0.0125,x.high.cutoff=3,y.cutoff=0.5,do.plot=F)
HP234_seurat<-ScaleData(HP234_seurat)
HP234_seurat<-RunPCA(HP234_seurat,pc.genes=HP234_seurat@var.genes,do.print=T,pcs.print=0,genes.print=0)
HP234_seurat=RunTSNE(HP234_seurat,do.fast=TRUE,dims.use=1:12)
save(HP234_seurat,file="HP234/HP234_seurat.Rdata")

HP234_seurat=SetAllIdent(HP234_seurat,id="putative_stage")
TSNEPlot(HP234_seurat,do.label=T,label.size=5,group.by="putative_stage")
TSNEPlot(HP234_seurat,do.label=T,label.size=5,group.by="orig.ident")
FeaturePlot(HP234_seurat,features.plot = "GYPA",no.legend = F)
FeaturePlot(HP234_seurat,features.plot = "MALAT1",no.legend = F)
FeaturePlot(HP234_seurat,features.plot = "NEAT1",no.legend = F)

HP234_seurat=FindClusters(HP234_seurat,dims.use = 1:12,force.recalc = T,resolution=0.5)
TSNEPlot(HP234_seurat,do.label=T,label.size=5)

table(HP234_seurat@meta.data$putative_stage)
table(HP234_seurat@meta.data$orig.ident)
HP234_seurat=FindClusters(HP234_seurat,dims.use = 1:12,force.recalc = T,resolution=3)
TSNEPlot(HP234_seurat,do.label=T,label.size=5) #for more clusters

HP234_seurat=CellCycleScoring(HP234_seurat, g2m.features=cc.genes$g2m.genes, s.features=cc.genes$s.genes, set.ident = FALSE)
TSNEPlot(HP234_seurat, group.by="Phase")

meta_data=HP234_seurat@meta.data
meta_data[meta_data$res.0.5 %in% c(4),"new_cluster"]="4"
meta_data[meta_data$res.0.5 %in% c(5),"new_cluster"]="5"
meta_data[meta_data$res.0.5 %in% c(1,2,6),"new_cluster"]="126"
meta_data[meta_data$res.0.5 %in% c(3),"new_cluster"]="3"
meta_data[meta_data$res.0.5 %in% c(0),"new_cluster"]="0"
meta_data[meta_data$res.0.5 %in% c(7),"new_cluster"]="7"
HP234_seurat@meta.data=meta_data
HP234_seurat=SetAllIdent(HP234_seurat,id="new_cluster")
markers_cluster=FindAllMarkers(HP234_seurat,only.pos=T,test.use="roc")
write.table(markers_cluster,"HP234/HP234_seurat.markers_cluster.roc.txt",sep="\t",row.names=F)

library(dplyr)
top_markers_cluster=markers_cluster %>% group_by(cluster) %>% top_n(30,-p_val)
top_markers_cluster$gene=as.character(top_markers_cluster$gene)
genes_plot=c(top_markers_cluster$gene[18:284],top_markers_cluster$gene[315:344],
             top_markers_cluster$gene[1:17],top_markers_cluster$gene[285:314])
#HBG1:17,TMSB4X:285,TYROBP:314
genes_plot=c(genes_plot[1:181],genes_plot[208:267],genes_plot[182:207],genes_plot[268:344])
DoHeatmap(HP234_seurat,genes.use=genes_plot,group.order = c(3,4,5,126,0,7))

#GO analysis
library(org.Hs.eg.db)
library(clusterProfiler)
library(DOSE)
go=read.gmt(gmtfile="E:/scRNA-Seq/global_data/refdata/c5.all.v6.2.symbols.gmt")
genes_used=markers_cluster[markers_cluster$p_val<0.05 & markers_cluster$cluster=="7","gene"]
eg=bitr(genes_used, fromType="SYMBOL", toType=c("SYMBOL","ENSEMBL", "ENTREZID"), OrgDb="org.Hs.eg.db")
eg_go=enricher(eg$SYMBOL,TERM2GENE=go,pvalueCutoff = 0.1)
dotplot(eg_go,title='GO',showCategory=30,font.size=8)
write.table(summary(eg_go),"HP234/eg_go.cluster7.txt",row.names = F,sep="\t")

#look at cluster 4,5
c4c5_seurat=SubsetData(HP234_seurat,ident.use=c(4,5))
markers_cluster_c4c5=FindAllMarkers(c4c5_seurat,only.pos=T,test.use="roc")
write.table(markers_cluster_c4c5,"HP234/HP234_seurat.markers_cluster_c4c5.roc.txt",sep="\t",row.names=F)


# throw cluster 7 away
Idents(HP234_seurat) <- 'new_cluster'
HP234_seurat <- subset(HP234_seurat, idents = 7 ,invert = TRUE)
save(HP234_seurat, file = 'HP234/HP234_seurat.Rdata')



# convert seurat object to the celldataset
HP234_seurat <- NormalizeData(HP234_seurat, normalization.method = "LogNormalize", scale.factor = 10000)
HP234_seurat <- ScaleData(HP234_seurat, features = rownames(HP234_seurat))
HP234_seurat <- FindVariableFeatures(HP234_seurat, selection.method = "disp")
HP234_seurat <- RunPCA(HP234_seurat)
HP234_seurat <- FindNeighbors(HP234_seurat, dims = 1:10)
HP234_seurat <- FindClusters(HP234_seurat, resolution = 0.5)
HP234_seurat <- RunUMAP(HP234_seurat, dims = 1:10, reduction = 'pca')
BM_cds <- as.CellDataSet(HP234_seurat)
saveRDS(BM_cds, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/Peng_Human_2020etal/BM_cds.rds")