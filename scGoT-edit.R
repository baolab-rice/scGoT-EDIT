library(Matrix)
library(matrixStats)
library(SC3)
library(SingleCellExperiment)
library(edgeR)
library(scater)
library(ggfortify)
library(ggplot2)
library(patchwork)
library(cowplot)
library(Seurat)
library(dplyr)
library(readr)
library(cli)
library(crayon)
library(hdf5r)
library(R6)
library(rlang)
library(scales)
library(reshape2)
library(ggplot2)
library(monocle)


s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes


# MiSeq_larger
#/Users/mingmingcao/Desktop/scRNAseq/scHBB/larger/scHBB/M04808/outs/filtered_feature_bc_matrix
#/Users/mingmingcao/Desktop/scRNAseq/scHBB/larger/scHBB_transcriptome/M04808/outs/filtered_feature_bc_matrix

# MiniSeq transcriptome
#/Users/mingmingcao/Desktop/scRNAseq/scHBB/Miniseq_20220831/MN01938/outs/filtered_feature_bc_matrix

# Merged transcriptome
# /Users/mingmingcao/Desktop/scRNAseq/scHBB/Miniseq_20220831/scHBB_transcriptome_merged_20220902/MN01938/outs/filtered_feature_bc_matrix
##### Import and quality control on scHBB
data_scHBB_read <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/larger/scHBB/M04808/outs/filtered_feature_bc_matrix")
data_scHBB <- CreateSeuratObject(counts = data_scHBB_read, project = "scHBB", min.cells = 1, min.features = 1)

data_scHBB[["percent.mt"]] <- PercentageFeatureSet(data_scHBB, pattern = "^MT")
Vinplot_scHBB <- VlnPlot(data_scHBB, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

plot1 <- FeatureScatter(data_scHBB, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_scHBB, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_scHBB <- plot1 + plot2

##### 
#### scHBB data normalization
data <- NormalizeData(data_scHBB, normalization.method = "LogNormalize", scale.factor = 100)


################## scHBB_transcriptome ####################

##### Import and quality control on scHBB_transcriptome
data_scHBBt_read <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/Miniseq_20220831/scHBB_transcriptome_merged_20220902/MN01938/outs/filtered_feature_bc_matrix")
data_scHBBt <- CreateSeuratObject(counts = data_scHBBt_read, project = "scHBB_transcriptome", min.cells = 6, min.features = 200)

data_scHBBt[["percent.mt"]] <- PercentageFeatureSet(data_scHBBt, pattern = "^MT")
Vinplot_scHBBt <- VlnPlot(data_scHBBt, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

plot1 <- FeatureScatter(data_scHBBt, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_scHBBt, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_scHBBt <- plot1 + plot2

##### TOP expressed gene
#### scHBB_transcriptome
data <- subset(data_scHBBt, subset = nFeature_RNA > 200 & percent.mt < 15)
data <- NormalizeData(data, normalization.method = "LogNormalize", scale.factor = 1000)
data <- FindVariableFeatures(data, selection.method = "disp") # , nfeatures = 200
# Identify the 10 most highly variable genes
top50 <- head(VariableFeatures(data), 50)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data)
plot2 <- LabelPoints(plot = plot1, points = top50, repel=T, max.overlaps = Inf)
topgeneplot_scHBBt <- plot1 + plot2

##### Display the results
Vinplot_scHBB
Features_scHBB
topgeneplot_scHBB

Vinplot_scHBBt
Features_scHBBt
topgeneplot_scHBBt

##### Scaling the data
# may have issue?
data <- ScaleData(data, features = rownames(data_scHBBt))

##### Perform linear dimensional reduction 
data <- RunPCA(data, features = rownames(data))
print(data[["pca"]], dims = 1:5, nfeatures = 5)
### Visualization
VizDimLoadings(data, dims = 1:2, reduction = "pca")
DimPlot(data, reduction = "pca")

##### Determine the dimensionality of the dataset
data <- JackStraw(data, num.replicate = 100)
data <- ScoreJackStraw(data, dims = 1:20)

JackStrawPlot(data, dims = 1:15)

ElbowPlot(data)

##### Cluster the cells
data <- FindNeighbors(data, dims = 1:10)
data <- FindClusters(data, resolution = 0.5)

##### tSNE
data <- RunTSNE(data, dims = 1:10)
DimPlot(data, 
        reduction = "tsne", 
        pt.size = 2.5,  
        label = TRUE,
        label.size = 20,
        label.color = "Red")

saveRDS(data, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB_transcriptome.rds")

# LOADDATA
data <- readRDS(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB_transcriptome.rds")

##### OPTION: Doublets detection
##### METHOD 1: DoubletFinder
remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
suppressMessages(require(DoubletFinder)) # What does this mean?

data.filt <- data
data.filt = RunPCA(data.filt, npcs = 20)
data.filt = RunUMAP(data.filt, dims = 1:10, verbose = F)
###### Test with expectation of 4% and 181/1342=13.5%

#sweep.res <- paramSweep_v3(data.filt) #sweep.stats <-
#summarizeSweep(sweep.res, GT = FALSE) #bcmvn <- find.pK(sweep.stats)
#barplot(bcmvn$BCmetric, names.arg = bcmvn$pK, las=2)

## FindIntegrationAnchors(object.list = data.filt, dims = 1:20)

nExp <- round(ncol(data.filt) * 0.13)
data.filt <- doubletFinder_v3(data.filt, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)
DF.name = colnames(data.filt@meta.data)[grepl("DF.classification", colnames(data.filt@meta.data))]
cowplot::plot_grid(ncol = 2, DimPlot(data.filt, group.by = "orig.ident") + NoAxes(),
                   DimPlot(data.filt, group.by = DF.name) + NoAxes())

data.filt_single = data.filt[, data.filt@meta.data[, DF.name] == "Singlet"]
dim(data.filt_single)

##### Finding differentiation expressed features (cluster bio-markers)
data.markers <- FindAllMarkers(data, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
data.markers %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

#cluster0.markers <- FindMarkers(data, ident.1 = 0, logfc.threshold = 0.25, test.use = "roc", only.pos = TRUE)
VlnPlot(data, features = c("HBB", "HBG2", "HBA2", "HBG1", "MALAT1", "HBA1", "TIMP1", "HBD", "HBE1"))

FeaturePlot(data, features = c("HBB", "HBG2", "HBA2", "HBG1", "MALAT1", "HBA1", "TIMP1", "HBD", "HBE1"))

data.markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) -> top10
DoHeatmap(data, features = top10$gene)

## Visualization
FeaturePlot(data, features  = "nCount_RNA", pt.size = 2.5)
FeaturePlot(data, features  = "nFeature_RNA", pt.size = 2.5)

HBB_allele <- read_csv("/Users/mingmingcao/Desktop/scRNAseq/scHBB/larger/scHBB/9_8_22_scRNA_seq_genotype_pilot.csv")

# Small_INDEL/Umod, Unmod/Unmod, LD/Unmod, LD/Small_INDEL, Small_INDEL/Small_INDEL, LD/LD, NULL/NULL


##### Mapping genotyping to transcriptome
test_data <- data
test_data <- AddMetaData(object = test_data, 
                         metadata = HBB_allele$alleles,
                         col.name = "alleles")
DimPlot(test_data, 
        reduction = "tsne", 
        group.by = 'alleles',
        cols = c("black","brown","purple","red","green","blue","gray"),
        pt.size = 3)

VlnPlot(test_data, group.by = 'alleles')


##### Alleles in each cluster
g <- ggplot(test_data@meta.data, aes(x = seurat_clusters, fill = factor(alleles)))
g + geom_bar(position = "fill") +
  scale_y_continuous(labels=scales::percent)

#### Calculate the percentage in each group
p <- test_data@meta.data %>%
  group_by(seurat_clusters, alleles) %>%
  summarise(cnt = n()) %>%
  mutate(freq = formattable::percent(cnt / sum(cnt)))
write.csv(p,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB_allele_freqs_in_cluster.csv")



##### Export data frame to csv
library(data.table)
count <- GetAssayData(object = data_scHBB, assay = "RNA", slot = "data")
table <- as.data.table(count, keep.rownames="feature")
fwrite(table, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB.csv")
write.csv(data_scHBB@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB_20220831.csv")

count <- GetAssayData(object = data, assay = "RNA", slot = "data")
table <- as.data.table(count, keep.rownames="feature")
fwrite(table, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/2022_0909_scHBB_transcriptome_merged.csv")
write.csv(data@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBBt_tSNE_cluster_20220906.csv")
