#library(Matrix)
#library(matrixStats)
#library(SC3)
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
library(monocle3)


s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

##### Import and quality control on scHBB
##nFeature_RNA is the number of genes detected in each cell. nCount_RNA is the total number of molecules detected within a cell. Low nFeature_RNA for a cell indicates that it may be dead/dying or an empty droplet. High nCount_RNA and/or nFeature_RNA indicates that the "cell" may in fact be a doublet (or multiplet)
### RNP_T3
data_RNP_T3_ <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/RNP_T3/outs/filtered_feature_bc_matrix")
data_RNP_T3 <- CreateSeuratObject(counts = data_RNP_T3_, project = "scHBB_RNP_T3", min.cells = 1, min.features = 1)

data_RNP_T3[["percent.mt"]] <- PercentageFeatureSet(data_RNP_T3, pattern = "^MT")
Vinplot_RNP_T3 <- VlnPlot(data_RNP_T3, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

plot1 <- FeatureScatter(data_RNP_T3, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_RNP_T3, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_RNP_T3 <- plot1 + plot2

# Add number of genes per UMI for each cell to metadata
data_RNP_T3$log10GenesPerUMI <- log10(data_RNP_T3$nFeature_RNA) / log10(data_RNP_T3$nCount_RNA)
metadata_RNP_T3 <- data_RNP_T3@meta.data
# Add cell IDs to metadata
metadata_RNP_T3$cells <- rownames(metadata_RNP_T3)
# Rename columns
metadata_RNP_T3 <- metadata_RNP_T3 %>%
  dplyr::rename(seq_folder = orig.ident,
                nUMI = nCount_RNA,
                nGene = nFeature_RNA)

# Visualize the number UMIs/transcripts per cell
metadata_RNP_T3 %>% 
  ggplot(aes(x=nUMI,color = "darkred", fill="pink")) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("log10 Cell density") +
  geom_vline(xintercept = 1000,color = "blue")

metadata_RNP_T3 %>% 
  ggplot(aes(x=percent.mt,color = "darkred", fill="pink")) + 
  geom_density(alpha = 0.2) + 
  theme_classic() +
  ylab("MT%") +
  geom_vline(xintercept = 5,color = "blue")

# Filter cells
data_RNP_T3s <- subset(data_RNP_T3, subset = nFeature_RNA > 200 & percent.mt < 15 & nFeature_RNA < 5000 & nCount_RNA > 1000)
# Normalize cells
data_RNP_T3s <- NormalizeData(data_RNP_T3s, normalization.method = "LogNormalize", scale.factor = 10000)


### UT_T3
data_UT_T3_ <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/UT_T3/outs/filtered_feature_bc_matrix")
data_UT_T3 <- CreateSeuratObject(counts = data_UT_T3_, project = "scHBB_UT_T3", min.cells = 1, min.features = 1)

data_UT_T3[["percent.mt"]] <- PercentageFeatureSet(data_UT_T3, pattern = "^MT")
Vinplot_UT_T3 <- VlnPlot(data_UT_T3, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

plot1 <- FeatureScatter(data_UT_T3, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_UT_T3, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_UT_T3 <- plot1 + plot2

# Filter cells
data_UT_T3s <- subset(data_UT_T3, subset = nFeature_RNA > 200 & percent.mt < 15 & nFeature_RNA < 5000 & nCount_RNA > 1000)
data_UT_T3s <- NormalizeData(data_UT_T3s, normalization.method = "LogNormalize", scale.factor = 10000)


### RD T3
data_RD_T3_ <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/RD_T3/outs/filtered_feature_bc_matrix")
data_RD_T3 <- CreateSeuratObject(counts = data_RD_T3_, project = "scHBB_RD_T3", min.cells = 1, min.features = 1)

data_RD_T3[["percent.mt"]] <- PercentageFeatureSet(data_RD_T3, pattern = "^MT")
Vinplot_RD_T3 <- VlnPlot(data_RD_T3, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

plot1 <- FeatureScatter(data_RD_T3, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_RD_T3, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_RD_T3 <- plot1 + plot2

# Filter cells
data_RD_T3s <- subset(data_RD_T3, subset = nFeature_RNA > 200 & percent.mt < 15 & nFeature_RNA < 5000 & nCount_RNA > 1000)
data_RD_T3s <- NormalizeData(data_RD_T3s, normalization.method = "LogNormalize", scale.factor = 10000)



### UT T1
data_UT_T1_ <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/UT_T1/filtered_feature_bc_matrix")
data_UT_T1 <- CreateSeuratObject(counts = data_UT_T1_, project = "scHBB_UT_T1", min.cells = 1, min.features = 1)
data_UT_T1[["percent.mt"]] <- PercentageFeatureSet(data_UT_T1, pattern = "^MT")
Vinplot_UT_T1 <- VlnPlot(data_UT_T1, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_UT_T1, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_UT_T1, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_UT_T1 <- plot1 + plot2
data_UT_T1s <- subset(data_UT_T1, subset = nFeature_RNA > 2000 & percent.mt < 10 & nFeature_RNA < 7500 & nCount_RNA > 2000)
data_UT_T1s <- NormalizeData(data_UT_T1s, normalization.method = "LogNormalize", scale.factor = 10000)

### RD T1
data_RD_T1_ <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/RD_T1/filtered_feature_bc_matrix")
data_RD_T1 <- CreateSeuratObject(counts = data_RD_T1_, project = "scHBB_RD_T1", min.cells = 1, min.features = 1)
data_RD_T1[["percent.mt"]] <- PercentageFeatureSet(data_RD_T1, pattern = "^MT")
Vinplot_RD_T1 <- VlnPlot(data_RD_T1, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_RD_T1, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_RD_T1, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_RD_T1 <- plot1 + plot2
data_RD_T1s <- subset(data_RD_T1, subset = nFeature_RNA > 2000 & percent.mt < 10 & nFeature_RNA < 7500 & nCount_RNA > 2000)
data_RD_T1s <- NormalizeData(data_RD_T1s, normalization.method = "LogNormalize", scale.factor = 10000)

### RNP T1
data_RNP_T1_ <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/RNP_T1/outs/filtered_feature_bc_matrix")
data_RNP_T1 <- CreateSeuratObject(counts = data_RNP_T1_, project = "scHBB_RNP_T1", min.cells = 1, min.features = 1)
data_RNP_T1[["percent.mt"]] <- PercentageFeatureSet(data_RNP_T1, pattern = "^MT")
Vinplot_RNP_T1 <- VlnPlot(data_RNP_T1, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_RNP_T1, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_RNP_T1, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_RNP_T1 <- plot1 + plot2
data_RNP_T1s <- subset(data_RNP_T1, subset = nFeature_RNA > 2000 & percent.mt < 10 & nFeature_RNA < 7500 & nCount_RNA > 2000)
data_RNP_T1s <- NormalizeData(data_RNP_T1s, normalization.method = "LogNormalize", scale.factor = 10000)

## RNP T2
data_RNP_T2_ <- Read10X("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/RNP_T2/outs/filtered_feature_bc_matrix")
data_RNP_T2 <- CreateSeuratObject(counts = data_RNP_T2_, project = "scHBB_RNP_T2", min.cells = 1, min.features = 1)
data_RNP_T2[["percent.mt"]] <- PercentageFeatureSet(data_RNP_T2, pattern = "^MT")
Vinplot_RNP_T2 <- VlnPlot(data_RNP_T2, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_RNP_T2, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_RNP_T2, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_RNP_T2 <- plot1 + plot2
data_RNP_T2s <- subset(data_RNP_T2, subset = nFeature_RNA > 2000 & percent.mt < 10 & nFeature_RNA < 7500 & nCount_RNA > 2000)
data_RNP_T2s <- NormalizeData(data_RNP_T2s, normalization.method = "LogNormalize", scale.factor = 10000)

## For checking the MT% 
data_UT_T1@meta.data %>% 
  ggplot(aes(x=percent.mt,color = "darkred", fill="pink")) + 
  geom_density(alpha = 0.2) + 
  xlim(0,25) +
  theme_classic() +
  ylab("MT%") +
  geom_vline(xintercept = 15,color = "blue")

######## Other QCs 
data_RNP_T3 <- PercentageFeatureSet(data_RNP_T3, "^RP[SL]", col.name = "percent_ribo")
selected_c <- WhichCells(data_RNP_T3, expression = nFeature_RNA > 200)
selected_f <- rownames(data_RNP_T3)[Matrix::rowSums(data_RNP_T3) > 3]

data_RNP_T3s2 <- subset(data_RNP_T3, features = selected_f, cells = selected_c)
dim(data_RNP_T3s2)

par(mar = c(4, 8, 2, 1))
C <- data_RNP_T3s2@assays$RNA@counts
C <- Matrix::t(Matrix::t(C)/Matrix::colSums(C)) * 100
most_expressed <- order(apply(C, 1, median), decreasing = T)[20:1]
boxplot(as.matrix(t(C[most_expressed, ])), cex = 0.1, las = 1, xlab = "% total count per cell",
        col = (scales::hue_pal())(20)[20:1], horizontal = TRUE)

## Mito/Ribo filtering
selected_mito <- WhichCells(data_RNP_T3s2, expression = percent.mt < 15)
selected_ribo <- WhichCells(data_RNP_T3s2, expression = percent_ribo > 0.05)

data_RNP_T3s2 <- subset(data_RNP_T3s2, cells = selected_mito)
data_RNP_T3s2 <- subset(data_RNP_T3s2, cells = selected_ribo)

data_RNP_T3s2 <- subset(data_RNP_T3s2, subset = nCount_RNA > 1000)

## Doublets filtering
suppressMessages(require(DoubletFinder))
nExp <- round(ncol(data_RNP_T3s2) * 0.023)  # expect 4% doublets
data_RNP_T3s2 = FindVariableFeatures(data_RNP_T3s2, verbose = F)
data_RNP_T3s2 = ScaleData(data_RNP_T3s2, vars.to.regress = c("nFeature_RNA", "percent.mt"),
                      verbose = F)
data_RNP_T3s2 = RunPCA(data_RNP_T3s2, verbose = F, npcs = 20)
data_RNP_T3s2 <- doubletFinder_v3(data_RNP_T3s2, pN = 0.25, pK = 0.09, nExp = nExp, PCs = 1:10)

DF.name = colnames(data_RNP_T3s2@meta.data)[grepl("DF.classification", colnames(data_RNP_T3s2@meta.data))]

cowplot::plot_grid(ncol = 2, DimPlot(data_RNP_T3s2) + NoAxes(),
                   DimPlot(data_RNP_T3s2, group.by = DF.name) + NoAxes())

VlnPlot(data_RNP_T3s2, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)

data_RNP_T3s2 = data_RNP_T3s2[, data_RNP_T3s2@meta.data[, DF.name] == "Singlet"]

data_RNP_T3s2 = RunUMAP(data_RNP_T3s2, dims = 1:10, verbose = F)








write.csv(data_RNP_T1s@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RNP1_BCs.csv")
write.csv(data_RNP_T2s@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RNP2_BCs.csv")
write.csv(data_RD_T1s@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RD1_BCs.csv")
write.csv(data_RD_T3s@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_RD3_BCs.csv")
write.csv(data_UT_T1s@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_UT1_BCs.csv")
write.csv(data_UT_T3s@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/BCs/scHBB_UT3_BCs.csv")

##### TOP expressed gene
#### RNP T3

data_RNP_T3s <- FindVariableFeatures(data_RNP_T3s, selection.method = "disp") # , nfeatures = 200
# Identify the 10 most highly variable genes
top50 <- head(VariableFeatures(data_RNP_T3s), 50)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data_RNP_T3s)
plot2 <- LabelPoints(plot = plot1, points = top50, repel=T, max.overlaps = Inf)
topgeneplot_RNP_T3s <- plot1 + plot2

#### UT T3

##### TOP expressed gene
data_UT_T3s <- FindVariableFeatures(data_UT_T3s, selection.method = "disp") # , nfeatures = 200
# Identify the 10 most highly variable genes
top50 <- head(VariableFeatures(data_UT_T3s), 50)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data_UT_T3s)
plot2 <- LabelPoints(plot = plot1, points = top50, repel=T, max.overlaps = Inf)
topgeneplot_UT_T3s <- plot1 + plot2


##### Merge objects and analysis
# RNP T3 & UT T3
data_RNP3vsUT3 <- merge(data_RNP_T3s, y = data_UT_T3s, add.cell.ids = c("RNP_T3", "UT_T3"), project = "scHBB_RNPvsUT")
# RNP T3 & RD T3 & UT T3
data_RNP_RD_UT_3 <- merge(data_RNP_T3s, y = c(data_UT_T3s,data_RD_T3s), add.cell.ids = c("RNP_T3", "UT_T3","RD_T3"), project = "scHBB_RNPvsRDvsUT_T3")
table(data_RNP_RD_UT_3$orig.ident)
# UT T1 & UT T3
data_UT <- merge(data_UT_T1s, y = data_UT_T3s, add.cell.ids = c("RNP_T3", "UT_T3"), project = "scHBB_UT_All")

##### Scaling the data
# may have issue?
data_RNP3vsUT3 <- ScaleData(data_RNP3vsUT3, features = rownames(data_RNP3vsUT3))
data_RNP_RD_UT_3 <- ScaleData(data_RNP_RD_UT_3, features = rownames(data_RNP_RD_UT_3))
data_UT <- ScaleData(data_UT, features = rownames(data_UT))

##### Perform linear dimensional reduction 
data_RNP3vsUT3 <- RunPCA(data_RNP3vsUT3, features = rownames(data_RNP3vsUT3))
data_RNP_RD_UT_3 <- RunPCA(data_RNP_RD_UT_3, features = rownames(data_RNP_RD_UT_3))
data_UT <- RunPCA(data_UT, features = rownames(data_UT))

print(data_RNP3vsUT3[["pca"]], dims = 1:5, nfeatures = 5)
### Visualization
VizDimLoadings(data_RNP3vsUT3, dims = 1:2, reduction = "pca")
DimPlot(data_RNP3vsUT3, reduction = "pca")

##### Determine the dimensionality of the dataset
data_RNP3vsUT3 <- JackStraw(data_RNP3vsUT3, num.replicate = 100)
data_RNP3vsUT3 <- ScoreJackStraw(data_RNP3vsUT3, dims = 1:20)



JackStrawPlot(data_RNP3vsUT3, dims = 1:15)

ElbowPlot(data_RNP3vsUT3)

##### Cluster the cells
data_RNP3vsUT3 <- FindNeighbors(data_RNP3vsUT3, dims = 1:10)
data_RNP3vsUT3 <- FindClusters(data_RNP3vsUT3, resolution = 0.5)

data_RNP_RD_UT_3 <- FindNeighbors(data_RNP_RD_UT_3, dims = 1:10)
data_RNP_RD_UT_3 <- FindClusters(data_RNP_RD_UT_3, resolution = 0.5)


##### UMAP
data_RNP3vsUT3 <- RunUMAP(data_RNP3vsUT3, dims = 1:10)
DimPlot(data_RNP3vsUT3, 
        reduction = "umap", 
        pt.size = 0.25,  
        label = TRUE,
        label.size = 7,
        label.color = "Red")


data_RNP_RD_UT_3 <- RunUMAP(data_RNP_RD_UT_3, dims = 1:10)
DimPlot(data_RNP_RD_UT_3, 
        reduction = "umap", 
        pt.size = 0.25,  
        label = TRUE,
        label.size = 7,
        label.color = "Red")

# Group by different project
DimPlot(data_RNP3vsUT3, 
        reduction = "umap", 
        pt.size = 0.25,  
        group.by="orig.ident",
        cols = c("red","blue"))

DimPlot(data_RNP_RD_UT_3, 
        reduction = "umap", 
        pt.size = 0.25,  
        group.by="orig.ident",
        cols = c("red","blue","green"))


saveRDS(data_RNP3vsUT3, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP3vsUT3_transcriptome.rds")
saveRDS(data_RNP_RD_UT_3, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP_RD_UT_3_transcriptome.rds")

# LOADDATA
data <- readRDS(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP_RD_UT_3_transcriptome.rds")

##### Finding differentiation expressed features (cluster bio-markers)
## Could use test.use = "MAST" to apply MAST test method
data.markers <- FindAllMarkers(data_RNP3vsUT3, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
data.markers %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

#cluster0.markers <- FindMarkers(data, ident.1 = 0, logfc.threshold = 0.25, test.use = "roc", only.pos = TRUE)

VlnPlot(data_RNP3vsUT3, features = c("HBB", "HBG2", "MALAT1", "HBG1", "FTL", "HBD", "FTH1", "CLC", "HBA2"))

FeaturePlot(data_RNP3vsUT3, features = c("HBB", "HBG2", "MALAT1", "HBG1", "FTL", "HBD", "FTH1", "CLC", "HBA2"))

data.markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) -> top10
DoHeatmap(data_RNP3vsUT3, features = top10$gene)

data.markers %>%
  group_by(cluster) %>%
  top_n(n = 20, wt = avg_log2FC) -> top20
DoHeatmap(data_RNP3vsUT3, features = top20$gene)


# RNP RD UT T3
data_RNP_RD_UT_3 <- readRDS(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP_RD_UT_3_transcriptome.rds")

data.markers <- FindAllMarkers(data_RNP_RD_UT_3, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
data.markers %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

data.markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) -> top10
DoHeatmap(data_RNP_RD_UT_3, features = top10$gene)


## Individual markers
cluster0.markers <- FindMarkers(data_RNP3vsUT3, ident.1 = 0, logfc.threshold = 0.25, test.use = "roc", only.pos = TRUE)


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




##### Cluster identification #####
# load gene set preparation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
# load cell type annotation function
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")








## Visualization
FeaturePlot(data, features  = "nCount_RNA", pt.size = 2.5)
FeaturePlot(data, features  = "nFeature_RNA", pt.size = 2.5)

HBB_allele <- read_csv("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/20230127_RNP_T3_genotyping_output_high_r13.csv")

# Small_INDEL/Umod, Unmod/Unmod, LD/Unmod, LD/Small_INDEL, Small_INDEL/Small_INDEL, LD/LD, NULL/NULL


##### Mapping genotyping to transcriptome
test_data <- data_RNP3vsUT3
test_data <- AddMetaData(object = test_data, 
                         metadata = HBB_allele_exclude$Genotype_group,
                         col.name = "Genotype_group")
DimPlot(test_data, 
        reduction = "umap", 
        group.by = 'Genotype_group',
        split.by = "orig.ident",
        cols = c('#e6194b', '#3cb44b', '#ffe119', '#4363d8', '#f58231', '#911eb4', '#46f0f0', '#f032e6', '#bcf60c', '#fabebe', '#008080', '#e6beff', '#9a6324', '#fffac8', '#800000', '#aaffc3', '#808000', '#ffd8b1', '#000075', '#808080', '#999999'),
        pt.size = 1)

VlnPlot(test_data, group.by = 'alleles')

### exclude NULL/NULL and multi
HBB_allele_exclude <- read_csv("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/20230130_RNP_T3_genotyping_output_high_r14.csv")
test_data <- data_RNP3vsUT3
test_data <- AddMetaData(object = test_data, 
             metadata = HBB_allele_exclude$Genotype_group,
             col.name = "Genotype_group")
test_data <- subset(
  x = test_data, 
  subset = Genotype_group == "EXCLUDE", 
  invert = TRUE)
DimPlot(test_data, 
        reduction = "umap", 
        group.by = 'Genotype_group',
        cols = c('#e6beff', '#808080', '#bcf60c', '#911eb4', '#808000', '#008080', '#000075', '#f032e6', '#ffd8b1', '#4363d8', '#46f0f0', '#f58231', '#aaffc3', '#ffe119','#3cb44b','#e6194b','#fabebe','#9a6324' ),
        order = c("LI/SI_Out","LD/SCD","HBD/LD","HBD/SCD","HBD/SI_In","SCD/SI_In","homo_HBD","homo_SCD","HBD/SI_Out","SI_In/SI_In","homo_SI_In","SI_In/SI_Out","LD/SI_In","SCD/SI_Out","homo_LD","homo_SI_Out","SI_Out/SI_Out","LD/SI_Out"),
        pt.size = 1)
# cols = c('darkblue','#f032e6','#64DD17','cyan', '#FFF8E1', '#E8EAF6', '#E0F7FA', '#FCE4EC', '#E8F5E9', '#FFEBEE', '#E0F7FA', '#F3E5F5', '#F9FBE7', '#fffac8', '#FFF3E0', '#aaffc3', '#DCEDC8', '#ffd8b1', '#ECEFF1', '#F5F5F5', '#D7CCC8')
#### Cell cycles analysis 
data_RNP3vsUT3 <- CellCycleScoring(data_RNP3vsUT3, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

DimPlot(data_RNP3vsUT3,
        reduction = 'umap',
        group.by = 'Phase')


data_RNP_RD_UT_3 <- CellCycleScoring(data_RNP_RD_UT_3, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

DimPlot(data_RNP_RD_UT_3,
        reduction = 'umap',
        group.by = 'Phase')

#### MT distribution
DimPlot(data_RNP3vsUT3,
        reduction = 'umap',
        group.by = 'Phase')

FeaturePlot(data_RNP3vsUT3, features  = "percent.mt", pt.size = 2.5)


##### Trajectory Analysis with Monocle 3
devtools::install_github('cole-trapnell-lab/monocle3')
install.packages("monocle3")
library(monocle3)
library(SeuratWrappers)
library(patchwork)

data_RNP3vsUT3 <- preprocess_cds(data_RNP3vsUT3, num_dim = 50)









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
























################################################################################

##### Export data frame to csv
library(data.table)
count <- GetAssayData(object = data_scHBB, assay = "RNA", slot = "data")
table <- as.data.table(count, keep.rownames="feature")
fwrite(table, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB.csv")
write.csv(data_scHBB@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB_20220831.csv")

count <- GetAssayData(object = data, assay = "RNA", slot = "data")
table <- as.data.table(count, keep.rownames="feature")
fwrite(table, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/2022_0909_scHBB_transcriptome_merged.csv")
write.csv(data_RNP_T3s@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP3_BCs.csv")
write.csv(data_RNP3vsUT3@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP3_vs_UT3_BCs.csv")







##### Stats in clusters
library(data.table)
library(magrittr)

md <- data_RNP3vsUT3@meta.data %>% as.data.table
md[, .N, by = c("orig.ident", "seurat_clusters", "nCount_RNA")]
md[, .N, by = c("orig.ident", "seurat_clusters")] %>% dcast(., orig.ident ~ seurat_clusters, value.var = "N")

RNP3_ <- subset(data_RNP3vsUT3@meta.data, data_RNP3vsUT3@meta.data$orig.ident == "scHBB_RNP_T3") 

RNP3_ %>%
  group_by(seurat_clusters)%>% 
  summarise(Mean=mean(nCount_RNA), Max=max(nCount_RNA), Min=min(nCount_RNA), Median=median(nCount_RNA), Std=sd(nCount_RNA))

UT3_ <- subset(data_RNP3vsUT3@meta.data, data_RNP3vsUT3@meta.data$orig.ident == "scHBB_UT_T3") 

UT3_ %>%
  group_by(seurat_clusters)%>% 
  summarise(Mean=mean(nCount_RNA), Max=max(nCount_RNA), Min=min(nCount_RNA), Median=median(nCount_RNA), Std=sd(nCount_RNA))






