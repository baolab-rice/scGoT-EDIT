#library(SingleCellExperiment)
library(edgeR)
#library(scater)
#library(ggfortify)
library(ggplot2)
#library(patchwork)
#library(cowplot)
library(Seurat)
library(tidyr)
library(dplyr)
library(readr)
library(data.table)
library(magrittr)
library(patchwork)
#library(cli)
#library(crayon)
#library(hdf5r)
#library(R6)
#library(rlang)
#library(scales)
#library(reshape2)
library(monocle)
library(monocle3)
#library(SeuratWrappers)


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