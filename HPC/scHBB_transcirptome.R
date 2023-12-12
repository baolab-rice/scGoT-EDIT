BiocManager::install("tidyverse","magrittr","ReactomePA","enrichplot")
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
#library(hdf5r)
library(R6)
library(rlang)
library(scales)
library(reshape2)
library(monocle)
library(monocle3)
library(SoupX)
library(scmap)
library(garnett)
library(harmony)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(liger)
library(SeuratWrappers)


# GO analysis
library(tidyverse)
library(magrittr)
library(ReactomePA)
library(clusterProfiler)
library(enrichplot)
library(DOSE)

library("extractCounts")
install.packages("extractCounts")

#library(abcCellmap)

#Blood_classifier_BM5 <- readRDS(file = '/home/ming/Desktop/scHBB/cellmarkers/Model_BM5.rds' )

data_RNP_int_harmony <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_RNP_int_harmony.rds')
data_T1_int_harmony <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T1_int_harmony.rds')
data_T3_int_harmony <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T3_int_harmony.rds')
data_UT_int_harmony <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_UT_int_harmony.rds')

data_RNP_int_seurat <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_RNP_int_seurat.rds')
data_T1_int_seurat <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T1_int_seurat.rds')
data_T3_int_seurat <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T3_int_seurat_mac.rds')
data_UT_int_seurat <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_UT_int_seurat.rds')

############################## IMPORTING DATA and SOUPX REMOVAL ##############################

# UT T1 #
data_UT_T1_ <- Read10X('/home/ming/Desktop/scHBB/Data/7_samples_202301/UT_T1/filtered_feature_bc_matrix')
data_UT_T1 <- CreateSeuratObject(counts = data_UT_T1_, project = "scHBB_UT_T1", min.cells = 1, min.features = 1)
data_UT_T1[["percent.mt"]] <- PercentageFeatureSet(data_UT_T1, pattern = "^MT")
Vinplot_UT_T1 <- VlnPlot(data_UT_T1, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_UT_T1, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_UT_T1, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_UT_T1 <- plot1 + plot2

# RD T1 #
data_RD_T1_ <- Read10X('/home/ming/Desktop/scHBB/Data/7_samples_202301/RD_T1/filtered_feature_bc_matrix')
data_RD_T1 <- CreateSeuratObject(counts = data_RD_T1_, project = "scHBB_RD_T1", min.cells = 1, min.features = 1)
data_RD_T1[["percent.mt"]] <- PercentageFeatureSet(data_RD_T1, pattern = "^MT")
Vinplot_RD_T1 <- VlnPlot(data_RD_T1, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_RD_T1, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_RD_T1, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_RD_T1 <- plot1 + plot2


# RNP T1 #
sc = load10X('/home/ming/Desktop/scHBB/Data/7_samples_202301/RNP_T1/outs')
sc = autoEstCont(sc)
out = adjustCounts(sc)
data_RNP_T1 <- CreateSeuratObject(counts = out, project = "scHBB_RNP_T1", min.cells = 1, min.features = 1)
data_RNP_T1[["percent.mt"]] <- PercentageFeatureSet(data_RNP_T1, pattern = "^MT")
Vinplot_RNP_T1 <- VlnPlot(data_RNP_T1, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_RNP_T1, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_RNP_T1, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_RNP_T1 <- plot1 + plot2

# RNP T2 #
sc = load10X("/home/ming/Desktop/scHBB/Data/7_samples_202301/RNP_T2/outs")
sc = autoEstCont(sc)
out = adjustCounts(sc)
data_RNP_T2 <- CreateSeuratObject(counts = out, project = "scHBB_RNP_T2", min.cells = 1, min.features = 1)
data_RNP_T2[["percent.mt"]] <- PercentageFeatureSet(data_RNP_T2, pattern = "^MT")
Vinplot_RNP_T2 <- VlnPlot(data_RNP_T2, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_RNP_T2, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_RNP_T2, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_RNP_T2 <- plot1 + plot2

# UT T3 #
sc = load10X("/home/ming/Desktop/scHBB/Data/7_samples_202301/UT_T3/outs")
sc = autoEstCont(sc)
out = adjustCounts(sc)
data_UT_T3 <- CreateSeuratObject(counts = out, project = "scHBB_UT_T3", min.cells = 1, min.features = 1)
data_UT_T3[["percent.mt"]] <- PercentageFeatureSet(data_UT_T3, pattern = "^MT")
Vinplot_UT_T3 <- VlnPlot(data_UT_T3, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_UT_T3, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_UT_T3, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_UT_T3 <- plot1 + plot2

# RNP T3 #
sc = load10X("/home/ming/Desktop/scHBB/Data/7_samples_202301/RNP_T3/outs")
sc = autoEstCont(sc)
out = adjustCounts(sc)
data_RNP_T3 <- CreateSeuratObject(counts = out, project = "scHBB_RNP_T3", min.cells = 1, min.features = 1)
data_RNP_T3[["percent.mt"]] <- PercentageFeatureSet(data_RNP_T3, pattern = "^MT")
Vinplot_RNP_T3 <- VlnPlot(data_RNP_T3, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_RNP_T3, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_RNP_T3, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_RNP_T3 <- plot1 + plot2

# RD T3 #
sc = load10X("/home/ming/Desktop/scHBB/Data/7_samples_202301/RD_T3/outs")
sc = autoEstCont(sc)
out = adjustCounts(sc)
data_RD_T3 <- CreateSeuratObject(counts = out, project = "scHBB_RD_T3", min.cells = 1, min.features = 1)
data_RD_T3[["percent.mt"]] <- PercentageFeatureSet(data_RD_T3, pattern = "^MT")
Vinplot_RD_T3 <- VlnPlot(data_RD_T3, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
plot1 <- FeatureScatter(data_RD_T3, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data_RD_T3, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
Features_data_RD_T3 <- plot1 + plot2


############################## QUALITY CONTRAL ##############################

###### DOUBLETS DECTECTION ######
suppressMessages(require(DoubletFinder))
nExp <- round(ncol(data_RNP_T3) * 0.04)  # expect 4% doublets
data_RNP_T3 <- FindVariableFeatures(data_RNP_T3, verbose = F)
data_RNP_T3 <- ScaleData(data_RNP_T3, vars.to.regress = c("nFeature_RNA", "percent.mt"),
                         verbose = F)
data_RNP_T3 <- RunPCA(data_RNP_T3, verbose = F, npcs = 20)
data_RNP_T3 <- doubletFinder_v3(data_RNP_T3, pN = 0.25, pK = 0.01, nExp = nExp, PCs = 1:10, sct = T)
DF.name = colnames(data_RNP_T3@meta.data)[grepl("DF.classification", colnames(data_RNP_T3@meta.data))]
cowplot::plot_grid(ncol = 2, DimPlot(data_RNP_T3) + NoAxes(),
                   DimPlot(data_RNP_T3, group.by = DF.name) + NoAxes())
VlnPlot(data_RNP_T3, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)
data_RNP_T3 = data_RNP_T3[, data_RNP_T3@meta.data[, DF.name] == "Singlet"]
dim(data_RNP_T3)


nExp <- round(ncol(data_RNP_T1) * 0.04)  # expect 4% doublets
data_RNP_T1 <- FindVariableFeatures(data_RNP_T1, verbose = F)
data_RNP_T1 <- ScaleData(data_RNP_T1, vars.to.regress = c("nFeature_RNA", "percent.mt"),
                         verbose = F)
data_RNP_T1 <- RunPCA(data_RNP_T1, verbose = F, npcs = 20)
data_RNP_T1 <- doubletFinder_v3(data_RNP_T1, pN = 0.25, pK = 0.01, nExp = nExp, PCs = 1:10, sct = T)
DF.name = colnames(data_RNP_T1@meta.data)[grepl("DF.classification", colnames(data_RNP_T1@meta.data))]
cowplot::plot_grid(ncol = 2, DimPlot(data_RNP_T1) + NoAxes(),
                   DimPlot(data_RNP_T1, group.by = DF.name) + NoAxes())
VlnPlot(data_RNP_T1, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)
data_RNP_T1 = data_RNP_T1[, data_RNP_T1@meta.data[, DF.name] == "Singlet"]
dim(data_RNP_T1)


nExp <- round(ncol(data_RNP_T2) * 0.04)  # expect 4% doublets
data_RNP_T2 <- FindVariableFeatures(data_RNP_T2, verbose = F)
data_RNP_T2 <- ScaleData(data_RNP_T2, vars.to.regress = c("nFeature_RNA", "percent.mt"),
                         verbose = F)
data_RNP_T2 <- RunPCA(data_RNP_T2, verbose = F, npcs = 20)
data_RNP_T2 <- doubletFinder_v3(data_RNP_T2, pN = 0.25, pK = 0.01, nExp = nExp, PCs = 1:10, sct = T)
DF.name = colnames(data_RNP_T2@meta.data)[grepl("DF.classification", colnames(data_RNP_T2@meta.data))]
cowplot::plot_grid(ncol = 2, DimPlot(data_RNP_T2) + NoAxes(),
                   DimPlot(data_RNP_T2, group.by = DF.name) + NoAxes())
VlnPlot(data_RNP_T2, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)
data_RNP_T2 = data_RNP_T2[, data_RNP_T2@meta.data[, DF.name] == "Singlet"]
dim(data_RNP_T2)


nExp <- round(ncol(data_UT_T1) * 0.04)  # expect 4% doublets
data_UT_T1 <- FindVariableFeatures(data_UT_T1, verbose = F)
data_UT_T1 <- ScaleData(data_UT_T1, vars.to.regress = c("nFeature_RNA", "percent.mt"),
                        verbose = F)
data_UT_T1 <- RunPCA(data_UT_T1, verbose = F, npcs = 20)
data_UT_T1 <- doubletFinder_v3(data_UT_T1, pN = 0.25, pK = 0.01, nExp = nExp, PCs = 1:10, sct = T)
DF.name = colnames(data_UT_T1@meta.data)[grepl("DF.classification", colnames(data_UT_T1@meta.data))]
cowplot::plot_grid(ncol = 2, DimPlot(data_UT_T1) + NoAxes(),
                   DimPlot(data_UT_T1, group.by = DF.name) + NoAxes())
VlnPlot(data_UT_T1, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)
data_UT_T1 = data_UT_T1[, data_UT_T1@meta.data[, DF.name] == "Singlet"]
dim(data_UT_T1)


nExp <- round(ncol(data_UT_T1) * 0.04)  # expect 4% doublets
data_UT_T3 <- FindVariableFeatures(data_UT_T3, verbose = F)
data_UT_T3 <- ScaleData(data_UT_T3, vars.to.regress = c("nFeature_RNA", "percent.mt"),
                        verbose = F)
data_UT_T3 <- RunPCA(data_UT_T3, verbose = F, npcs = 20)
data_UT_T3 <- doubletFinder_v3(data_UT_T3, pN = 0.25, pK = 0.01, nExp = nExp, PCs = 1:10, sct = T)
DF.name = colnames(data_UT_T3@meta.data)[grepl("DF.classification", colnames(data_UT_T1@meta.data))]
cowplot::plot_grid(ncol = 2, DimPlot(data_UT_T3) + NoAxes(),
                   DimPlot(data_UT_T3, group.by = DF.name) + NoAxes())
VlnPlot(data_UT_T3, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)
data_UT_T3 = data_UT_T3[, data_UT_T3@meta.data[, DF.name] == "Singlet"]
dim(data_UT_T3)


nExp <- round(ncol(data_RD_T1) * 0.04)  # expect 4% doublets
data_RD_T1 <- FindVariableFeatures(data_RD_T1, verbose = F)
data_RD_T1 <- ScaleData(data_RD_T1, vars.to.regress = c("nFeature_RNA", "percent.mt"),
                        verbose = F)
data_RD_T1 <- RunPCA(data_RD_T1, verbose = F, npcs = 20)
data_RD_T1 <- doubletFinder_v3(data_RD_T1, pN = 0.25, pK = 0.01, nExp = nExp, PCs = 1:10, sct = T)
DF.name = colnames(data_RD_T1@meta.data)[grepl("DF.classification", colnames(data_RD_T1@meta.data))]
cowplot::plot_grid(ncol = 2, DimPlot(data_RD_T1) + NoAxes(),
                   DimPlot(data_RD_T1, group.by = DF.name) + NoAxes())
VlnPlot(data_RD_T1, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)
data_RD_T1 = data_RD_T1[, data_RD_T1@meta.data[, DF.name] == "Singlet"]
dim(data_RD_T1)


nExp <- round(ncol(data_RD_T3) * 0.04)  # expect 4% doublets
data_RD_T3 <- FindVariableFeatures(data_RD_T3, verbose = F)
data_RD_T3 <- ScaleData(data_RD_T3, vars.to.regress = c("nFeature_RNA", "percent.mt"),
                        verbose = F)
data_RD_T3 <- RunPCA(data_RD_T3, verbose = F, npcs = 20)
data_RD_T3 <- doubletFinder_v3(data_RD_T3, pN = 0.25, pK = 0.01, nExp = nExp, PCs = 1:10, sct = T)
DF.name = colnames(data_RD_T3@meta.data)[grepl("DF.classification", colnames(data_RD_T3@meta.data))]
cowplot::plot_grid(ncol = 2, DimPlot(data_RD_T3) + NoAxes(),
                   DimPlot(data_RD_T3, group.by = DF.name) + NoAxes())
VlnPlot(data_RD_T3, features = "nFeature_RNA", group.by = DF.name, pt.size = 0.1)
data_RD_T3 = data_RD_T3[, data_RD_T3@meta.data[, DF.name] == "Singlet"]
dim(data_RD_T3)


###### FEATURE & COUNTS ######
data_UT_T1s <- subset(data_UT_T1, subset = nFeature_RNA > 2000 & percent.mt < 12.5 & nFeature_RNA < 7500 & nCount_RNA > 1000)
data_UT_T1s <- NormalizeData(data_UT_T1s, normalization.method = "LogNormalize", scale.factor = 10000)

data_RD_T1s <- subset(data_RD_T1, subset = nFeature_RNA > 2000 & percent.mt < 12.5 & nFeature_RNA < 7500 & nCount_RNA > 1000)
data_RD_T1s <- NormalizeData(data_RD_T1s, normalization.method = "LogNormalize", scale.factor = 10000)

data_RNP_T1s <- subset(data_RNP_T1, subset = nFeature_RNA > 2000 & percent.mt < 12.5 & nFeature_RNA < 7500 & nCount_RNA > 1000)
data_RNP_T1s <- NormalizeData(data_RNP_T1s, normalization.method = "LogNormalize", scale.factor = 10000)

data_RNP_T2s <- subset(data_RNP_T2, subset = nFeature_RNA > 2000 & percent.mt < 12.5 & nFeature_RNA < 7500 & nCount_RNA > 1000)
data_RNP_T2s <- NormalizeData(data_RNP_T2s, normalization.method = "LogNormalize", scale.factor = 10000)

data_RNP_T3s <- subset(data_RNP_T3, subset = nFeature_RNA > 200 & percent.mt < 12.5 & nFeature_RNA < 7500 & nCount_RNA > 1000)
data_RNP_T3s <- NormalizeData(data_RNP_T3s, normalization.method = "LogNormalize", scale.factor = 10000)

data_UT_T3s <- subset(data_UT_T3, subset = nFeature_RNA > 200 & percent.mt < 12.5 & nFeature_RNA < 7500 & nCount_RNA > 1000)
data_UT_T3s <- NormalizeData(data_UT_T3s, normalization.method = "LogNormalize", scale.factor = 10000)

data_RD_T3s <- subset(data_RD_T3, subset = nFeature_RNA > 200 & percent.mt < 12.5 & nFeature_RNA < 7500 & nCount_RNA > 1000)
data_RD_T3s <- NormalizeData(data_RD_T3s, normalization.method = "LogNormalize", scale.factor = 10000)



############################## TOP EXPRESSED GENE ##############################
data_UT_T1s <- FindVariableFeatures(data_UT_T1s, selection.method = "disp") # , nfeatures = 200
# Identify the 10 most highly variable genes
top50 <- head(VariableFeatures(data_UT_T1s), 50)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data_UT_T1s)
plot2_UT_T1s  <- LabelPoints(plot = plot1, points = top50, repel=T, max.overlaps = Inf)

data_RD_T1s <- FindVariableFeatures(data_RD_T1s, selection.method = "disp") # , nfeatures = 200
# Identify the 10 most highly variable genes
top50 <- head(VariableFeatures(data_RD_T1s), 50)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data_RD_T1s)
plot2_RD_T1s  <- LabelPoints(plot = plot1, points = top50, repel=T, max.overlaps = Inf)

data_RNP_T1s <- FindVariableFeatures(data_RNP_T1s, selection.method = "disp") # , nfeatures = 200
# Identify the 10 most highly variable genes
top50 <- head(VariableFeatures(data_RNP_T1s), 50)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data_RNP_T1s)
plot2_RNP_T1s  <- LabelPoints(plot = plot1, points = top50, repel=T, max.overlaps = Inf)

data_RNP_T2s <- FindVariableFeatures(data_RNP_T2s, selection.method = "disp") # , nfeatures = 200
# Identify the 10 most highly variable genes
top50 <- head(VariableFeatures(data_RNP_T2s), 50)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data_RNP_T2s)
plot2_RNP_T2s  <- LabelPoints(plot = plot1, points = top50, repel=T, max.overlaps = Inf)

data_UT_T3s <- FindVariableFeatures(data_UT_T3s, selection.method = "disp") # , nfeatures = 200
# Identify the 10 most highly variable genes
top50 <- head(VariableFeatures(data_UT_T3s), 50)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data_UT_T3s)
plot2_UT_T3s  <- LabelPoints(plot = plot1, points = top50, repel=T, max.overlaps = Inf)

data_RD_T3s <- FindVariableFeatures(data_RD_T3s, selection.method = "disp") # , nfeatures = 200
# Identify the 10 most highly variable genes
top50 <- head(VariableFeatures(data_RD_T3s), 50)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data_RD_T3s)
plot2_RD_T3s  <- LabelPoints(plot = plot1, points = top50, repel=T, max.overlaps = Inf)


data_RNP_T3s <- FindVariableFeatures(data_RNP_T3s, selection.method = "disp") # , nfeatures = 200
# Identify the 10 most highly variable genes
top50 <- head(VariableFeatures(data_RNP_T3s), 50)
# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data_RNP_T3s)
plot2_RNP_T3s  <- LabelPoints(plot = plot1, points = top50, repel=T, max.overlaps = Inf)


############################## MERGING AND SCALING ##############################

##### Merge objects and analysis
# RNP T3 & RD T3 & UT T3
data_T3 <- merge(data_RNP_T3s, y = c(data_UT_T3s,data_RD_T3s), add.cell.ids = c("RNP_T3", "UT_T3","RD_T3"), project = "scHBB_RNPvsRDvsUT_T3")
data_T3 <- ScaleData(data_T3, features = rownames(data_T3))
#table(data_RNP_RD_UT_3$orig.ident)

# RNP T1 & RD T1 & UT T1
data_T1 <- merge(data_RNP_T1s, y = c(data_UT_T1s,data_RD_T1s), add.cell.ids = c("RNP_T1", "UT_T1","RD_T1"), project = "scHBB_RNPvsRDvsUT_T1")
data_T1 <- ScaleData(data_T1, features = rownames(data_T1))

# UT T1 & UT T3
data_UT <- merge(data_UT_T1s, y = data_UT_T3s, add.cell.ids = c("UT_T1", "UT_T3"), project = "scHBB_UT_All")
data_UT <- ScaleData(data_UT, features = rownames(data_UT))

# RD T1 & RD T3
data_RD <- merge(data_RD_T1s, y = data_RD_T3s, add.cell.ids = c("RD_T1", "RD_T3"), project = "scHBB_RD_All")
data_RD <- ScaleData(data_RD, features = rownames(data_RD))

# RNP T1 & RNP T2 & RNP T3
data_RNP <- merge(data_RNP_T1s, y = c(data_RNP_T2s,data_RNP_T3s), add.cell.ids = c("RNP_T1", "RNP_T2", "RNP_T3"), project = "scHBB_RNP_All")
data_RNP <- ScaleData(data_RNP, features = rownames(data_RNP))

# All
data_all  <- merge(data_RNP_T3s, y = c(data_UT_T3s,data_RD_T3s,data_RNP_T1s,data_UT_T1s,data_RD_T1s,data_RNP_T2s), add.cell.ids = c("RNP_T3", "UT_T3","RD_T3","RNP_T1","UT_T1","RD_T1","RNP_T2"), project = "scHBB_All")
data_all <- ScaleData(data_all, features = rownames(data_all))



############################## PCA ##############################
data_T3 <- RunPCA(data_T3, features = rownames(data_T3))
data_T1 <- RunPCA(data_T1, features = rownames(data_T1))
data_UT <- RunPCA(data_UT, features = rownames(data_UT))
data_RD <- RunPCA(data_RD, features = rownames(data_RD))
data_RNP <- RunPCA(data_RNP, features = rownames(data_RNP))
data_all <- RunPCA(data_all, features = rownames(data_all))

############################## UMAP CLUSTERING ##############################
data_T3 <- FindNeighbors(data_T3, dims = 1:10)
data_T3 <- FindClusters(data_T3, resolution = 0.5)
data_T3 <- RunUMAP(data_T3, dims = 1:10, reduction = 'pca')

data_T1 <- FindNeighbors(data_T1, dims = 1:10)
data_T1 <- FindClusters(data_T1, resolution = 0.5)
data_T1 <- RunUMAP(data_T1, dims = 1:10, reduction = 'pca')

data_UT <- FindNeighbors(data_UT, dims = 1:10)
data_UT <- FindClusters(data_UT, resolution = 0.5)
data_UT <- RunUMAP(data_UT, dims = 1:10, reduction = 'pca')

data_RD <- FindNeighbors(data_RD, dims = 1:10)
data_RD <- FindClusters(data_RD, resolution = 0.5)
data_RD <- RunUMAP(data_RD, dims = 1:10, reduction = 'pca')

data_RNP <- FindNeighbors(data_RNP, dims = 1:10)
data_RNP <- FindClusters(data_RNP, resolution = 0.5)
data_RNP <- RunUMAP(data_RNP, dims = 1:10, reduction = 'pca')

data_all <- FindNeighbors(data_all, dims = 1:10)
data_all <- FindClusters(data_all, resolution = 0.5)
data_all <- RunUMAP(data_all, dims = 1:10, reduction = 'pca')

data_T3 <- RunTSNE(data_T3, dims = 1:10, reduction = 'pca')

DimPlot(data_T3,
        reduction = 'tsne',
        pt.size = 1)
FeaturePlot(data_T3,
            reduction = 'tsne',
            pt.size = 1,
            features = 'HBB',
            cols = c("lightgrey","red"))
DimPlot(data_T3, reduction = 'umap',
        pt.size = 1)
FeaturePlot(data_T3,
            reduction = 'umap',
            pt.size = 1,
            features = 'HBB',
            cols = c("lightgrey","red"))
############################## CLUSTER VISUALIZATION ##############################
DimPlot(data_T1,reduction = "umap", label = TRUE, label.color = "red", label.size = 10)
DimPlot(data_T1,
        reduction = "umap",
        pt.size = 0.25,
        group.by="orig.ident",
        cols = c("red","blue","green"))

DimPlot(data_T3,reduction = "umap", label = TRUE, label.color = "red", label.size = 10)
DimPlot(data_T3,
        reduction = "umap",
        pt.size = 0.25,
        group.by="orig.ident",
        cols = c("red","blue","green"))

DimPlot(data_UT,reduction = "umap", label = TRUE, label.color = "red", label.size = 10)
DimPlot(data_UT,
        reduction = "umap",
        pt.size = 0.25,
        group.by="orig.ident",
        cols = c("red","blue"))

DimPlot(data_RD,reduction = "umap", label = TRUE, label.color = "red", label.size = 10)
DimPlot(data_RD,
        reduction = "umap",
        pt.size = 0.25,
        group.by="orig.ident",
        cols = c("red","blue"))

DimPlot(data_RNP,reduction = "umap", label = TRUE, label.color = "red", label.size = 10)
DimPlot(data_RNP,
        reduction = "umap",
        pt.size = 0.25,
        group.by="orig.ident",
        cols = c("red","blue","green"))

DimPlot(data_all,reduction = "umap", label = TRUE, label.color = "red", label.size = 10)
DimPlot(data_all,
        reduction = "umap",
        pt.size = 0.25,
        group.by="orig.ident",
        cols = c("red","blue","green","orange","purple","lightblue","pink"))


############################## CHECKPOINT 1: MERGED DATASETS ########################
saveRDS(data_T1,file = '/home/ming/Desktop/scHBB/data_T1_merged.rds')
saveRDS(data_T3,file = '/home/ming/Desktop/scHBB/data_T3_merged.rds')
saveRDS(data_UT,file = '/home/ming/Desktop/scHBB/data_UT_merged.rds')
saveRDS(data_RD,file = '/home/ming/Desktop/scHBB/data_RD_merged.rds')
saveRDS(data_RNP,file = '/home/ming/Desktop/scHBB/data_RNP_merged.rds')

data_T1 <- readRDS(file = '/home/ming/Desktop/scHBB/data_T1_merged.rds')
data_T3 <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/data_T3_merged.rds')
data_UT <- readRDS(file = '/home/ming/Desktop/scHBB/data_UT_merged.rds')
data_RD <- readRDS(file = '/home/ming/Desktop/scHBB/data_RD_merged.rds')
data_RNP <- readRDS(file = '/home/ming/Desktop/scHBB/data_RNP_merged.rds')
############################## INTEGRATION ##############################

### Prepare ###
# RNP T3 & RD T3 & UT T3
data_T3m <- merge(data_RNP_T3s, y = c(data_UT_T3s,data_RD_T3s), add.cell.ids = c("RNP_T3", "UT_T3","RD_T3"), project = "scHBB_RNPvsRDvsUT_T3")
# RNP T1 & RD T1 & UT T1
data_T1m <- merge(data_RNP_T1s, y = c(data_UT_T1s,data_RD_T1s), add.cell.ids = c("RNP_T1", "UT_T1","RD_T1"), project = "scHBB_RNPvsRDvsUT_T1")
# UT T1 & UT T3
data_UTm <- merge(data_UT_T1s, y = data_UT_T3s, add.cell.ids = c("UT_T1", "UT_T3"), project = "scHBB_UT_All")
# RD T1 & RD T3
data_RDm <- merge(data_RD_T1s, y = data_RD_T3s, add.cell.ids = c("RD_T1", "RD_T3"), project = "scHBB_RD_All")
# RNP T1 & RNP T2 & RNP T3
data_RNPm <- merge(data_RNP_T1s, y = c(data_RNP_T2s,data_RNP_T3s), add.cell.ids = c("RNP_T1", "RNP_T2", "RNP_T3"), project = "scHBB_RNP_All")
# All
data_allm  <- merge(data_RNP_T3s, y = c(data_UT_T3s,data_RD_T3s,data_RNP_T1s,data_UT_T1s,data_RD_T1s,data_RNP_T2s), add.cell.ids = c("RNP_T3", "UT_T3","RD_T3","RNP_T1","UT_T1","RD_T1","RNP_T2"), project = "scHBB_All")




############################## Seurat ##############################

# T1
data_T1.list <- SplitObject(data_T1m, split.by = "orig.ident")

data_T1.list <- lapply(X = data_T1.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

# select features that are repeatedly variable across datasets for integration
features_T1 <- SelectIntegrationFeatures(object.list = data_T1.list)

anchors_T1 <- FindIntegrationAnchors(object.list = data_T1.list, anchor.features = features_T1)

data_T1_int_seurat <- IntegrateData(anchorset = anchors_T1)

# UMAP and DimPlot
data_T1_int_seurat <- ScaleData(data_T1_int_seurat, verbose = FALSE)
data_T1_int_seurat <- RunPCA(data_T1_int_seurat, npcs = 30, verbose = FALSE)
data_T1_int_seurat <- FindNeighbors(data_T1_int_seurat, reduction = "pca", dims = 1:30)
data_T1_int_seurat <- FindClusters(data_T1_int_seurat, resolution = 0.5)
data_T1_int_seurat <- RunUMAP(data_T1_int_seurat, reduction = "pca", dims = 1:30)

p1 <- DimPlot(data_T1_int_seurat, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_T1_int_seurat, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1)
data_T1_int_seurat_dimplot <- p1 + p2

FeaturePlot(data_T1_int_seurat,
            features = "HBB",
            pt.size = 1,
            cols = c("lightgrey","red"))


# T3
data_T3.list <- SplitObject(data_T3m, split.by = "orig.ident")


data_T3.list <- lapply(X = data_T3.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

# select features that are repeatedly variable across datasets for integration
features_T3 <- SelectIntegrationFeatures(object.list = data_T3.list)

anchors_T3 <- FindIntegrationAnchors(object.list = data_T3.list, anchor.features = features_T3)

data_T3_int_seurat <- IntegrateData(anchorset = anchors_T3)

# UMAP and DimPlot
data_T3_int_seurat <- ScaleData(data_T3_int_seurat, verbose = FALSE)
data_T3_int_seurat <- RunPCA(data_T3_int_seurat, npcs = 30, verbose = FALSE)
data_T3_int_seurat <- FindNeighbors(data_T3_int_seurat, reduction = "pca", dims = 1:30)
data_T3_int_seurat <- FindClusters(data_T3_int_seurat, resolution = 0.5)
data_T3_int_seurat <- RunUMAP(data_T3_int_seurat, reduction = "pca", dims = 1:30)
p1 <- DimPlot(data_T3_int_seurat, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_T3_int_seurat, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1)
data_T3_int_seurat_dimplot <- p1 + p2

# Cell annotation
#This is not working : cds_T3_int_seurat <- as.CellDataSet(data_T3_int_seurat)
# convert seurat object to CDS manually
#Extract data, phenotype data, and feature data from the SeuratObject
data <- as(as.matrix(data_T3_int_seurat@assays$RNA@data), 'sparseMatrix')

pd <- new('AnnotatedDataFrame', data = data_T3_int_seurat@meta.data)

fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)

#Construct monocle cds
cds_T3_int_seurat <- newCellDataSet(data,
                                    phenoData = pd,
                                    featureData = fd,
                                    expressionFamily = uninormal())

cds_T3_int_seurat <- estimateSizeFactors(cds_T3_int_seurat)

cds_T3_int_seurat <- classify_cells(cds_T3_int_seurat, Blood_classifier_BM5,
                                    db = org.Hs.eg.db,
                                    cluster_extend = TRUE,
                                    cds_gene_id_type = "SYMBOL")

data_T3_int_seurat$garnett_cluster <- cds_T3_int_seurat@phenoData@data$garnett_cluster
data_T3_int_seurat$cell_type <- cds_T3_int_seurat@phenoData@data$cell_type
data_T3_int_seurat$cluster_ext_type <- cds_T3_int_seurat@phenoData@data$cluster_ext_type
data_T3_int_seurat@meta.data$cell_type <- factor(x = data_T3_int_seurat@meta.data$cell_type, levels = c("BasoE/ProE","early-PolyE","late-PolyE","early-OrthoE","late-OrthoE","Unknown"))

DimPlot(data_T3_int_seurat,
        group.by = "cell_type",
        cols = c("red","green","purple","blue","orange","pink"),
        pt.size = 1)

data_T3_int_seurat$merged_cluster <- data_T3@meta.data$seurat_clusters
data_T3_int_seurat$merged_cluster[data_T3_int_seurat$merged_cluster != 1 & data_T3_int_seurat$merged_cluster != 9] <- 0

DimPlot(data_T3_int_seurat,
        group.by = "merged_cluster",
        pt.size = 1)

FeaturePlot(data_T3_int_seurat,
            features = "HBB",
            pt.size = 1,
            cols = c("lightgrey","red"))

# UT
data_UT.list <- SplitObject(data_UTm, split.by = "orig.ident")


data_UT.list <- lapply(X = data_UT.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

# select features that are repeatedly variable across datasets for integration
features_UT <- SelectIntegrationFeatures(object.list = data_UT.list)

anchors_UT <- FindIntegrationAnchors(object.list = data_UT.list, anchor.features = features_UT)

data_UT_int_seurat <- IntegrateData(anchorset = anchors_UT)

# UMAP and DimPlot
data_UT_int_seurat <- ScaleData(data_UT_int_seurat, verbose = FALSE)
data_UT_int_seurat <- RunPCA(data_UT_int_seurat, npcs = 30, verbose = FALSE)
data_UT_int_seurat <- RunUMAP(data_UT_int_seurat, reduction = "pca", dims = 1:30)
data_UT_int_seurat <- FindNeighbors(data_UT_int_seurat, reduction = "pca", dims = 1:30)
data_UT_int_seurat <- FindClusters(data_UT_int_seurat, resolution = 0.5)

p1 <- DimPlot(data_UT_int_seurat, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_UT_int_seurat, reduction = "umap", label = TRUE, repel = TRUE)
data_UT_int_seurat_dimplot <- p1 + p2

FeaturePlot(data_UT_int_seurat,
            features = "HBB",
            pt.size = 1,
            cols = c("lightgrey","red"))

#Extract data, phenotype data, and feature data from the SeuratObject
data <- as(as.matrix(data_UT_int_seurat@assays$RNA@data), 'sparseMatrix')

pd <- new('AnnotatedDataFrame', data = data_UT_int_seurat@meta.data)

fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)

#Construct monocle cds
cds_UT_int_seurat <- newCellDataSet(data,
                                    phenoData = pd,
                                    featureData = fd,
                                    expressionFamily = uninormal())

cds_UT_int_seurat <- estimateSizeFactors(cds_UT_int_seurat)

cds_UT_int_seurat <- classify_cells(cds_UT_int_seurat, Blood_classifier_BM5,
                                    db = org.Hs.eg.db,
                                    cluster_extend = TRUE,
                                    cds_gene_id_type = "SYMBOL")

data_UT_int_seurat$garnett_cluster <- cds_UT_int_seurat@phenoData@data$garnett_cluster
data_UT_int_seurat$cell_type <- cds_UT_int_seurat@phenoData@data$cell_type
data_UT_int_seurat$cluster_ext_type <- cds_UT_int_seurat@phenoData@data$cluster_ext_type
data_UT_int_seurat@meta.data$cell_type <- factor(x = data_UT_int_seurat@meta.data$cell_type, levels = c("BasoE/ProE","early-PolyE","late-PolyE","early-OrthoE","late-OrthoE","Unknown"))

DimPlot(data_UT_int_seurat,
        group.by = "cell_type",
        cols = c("red","green","purple","blue","orange","pink"),
        pt.size = 1)


# RNP
data_RNP.list <- SplitObject(data_RNPm, split.by = "orig.ident")


data_RNP.list <- lapply(X = data_RNP.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

# select features that are repeatedly variable across datasets for integration
features_RNP <- SelectIntegrationFeatures(object.list = data_RNP.list)

anchors_RNP <- FindIntegrationAnchors(object.list = data_RNP.list, anchor.features = features_RNP)

data_RNP_int_seurat <- IntegrateData(anchorset = anchors_RNP)

# UMAP and DimPlot
data_RNP_int_seurat <- ScaleData(data_RNP_int_seurat, verbose = FALSE)
data_RNP_int_seurat <- RunPCA(data_RNP_int_seurat, npcs = 30, verbose = FALSE)
data_RNP_int_seurat <- RunUMAP(data_RNP_int_seurat, reduction = "pca", dims = 1:30)
data_RNP_int_seurat <- FindNeighbors(data_RNP_int_seurat, reduction = "pca", dims = 1:30)
data_RNP_int_seurat <- FindClusters(data_RNP_int_seurat, resolution = 0.5)

p1 <- DimPlot(data_RNP_int_seurat, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_RNP_int_seurat, reduction = "umap", label = TRUE, repel = TRUE)
data_RNP_int_seurat_dimplot <- p1 + p2

data_RNP_int_seurat$merged_cluster <- data_RNP@meta.data$seurat_clusters
data_RNP_int_seurat$merged_cluster[data_RNP_int_seurat$merged_cluster != 2 & data_RNP_int_seurat$merged_cluster != 7] <- 0

DimPlot(data_RNP_int_seurat,
        group.by = "merged_cluster",
        pt.size = 1)

data <- as(as.matrix(data_RNP_int_seurat@assays$RNA@data), 'sparseMatrix')

pd <- new('AnnotatedDataFrame', data = data_RNP_int_seurat@meta.data)

fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)

# RNP (mask HBB)

counts <- GetAssayData(data_RNPm, assay = "RNA")
counts <- counts[-(which(rownames(counts) %in% c('HBB'))),]
obj_new <- subset(data_RNPm, features = rownames(counts))

data_RNP.list <- SplitObject(obj_new, split.by = "orig.ident")


data_RNP.list <- lapply(X = data_RNP.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})



# select features that are repeatedly variable across datasets for integration
features_RNP <- SelectIntegrationFeatures(object.list = data_RNP.list)

anchors_RNP <- FindIntegrationAnchors(object.list = data_RNP.list, anchor.features = features_RNP)

data_RNP_int_seurat_no_HBB <- IntegrateData(anchorset = anchors_RNP)

# UMAP and DimPlot
data_RNP_int_seurat_no_HBB <- ScaleData(data_RNP_int_seurat_no_HBB, verbose = FALSE)
data_RNP_int_seurat_no_HBB <- RunPCA(data_RNP_int_seurat_no_HBB, npcs = 30, verbose = FALSE)
data_RNP_int_seurat_no_HBB <- RunUMAP(data_RNP_int_seurat_no_HBB, reduction = "pca", dims = 1:30)
data_RNP_int_seurat_no_HBB <- FindNeighbors(data_RNP_int_seurat_no_HBB, reduction = "pca", dims = 1:30)
data_RNP_int_seurat_no_HBB <- FindClusters(data_RNP_int_seurat_no_HBB, resolution = 0.5)

p1 <- DimPlot(data_RNP_int_seurat_no_HBB, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_RNP_int_seurat_no_HBB, reduction = "umap", label = TRUE, repel = TRUE)
data_RNP_int_seurat_no_HBB_dimplot <- p1 + p2

# RNP (mask 'HBB','HBA1','HBA2','HBG2','HBG1','HBD')

counts <- GetAssayData(data_RNPm, assay = "RNA")
counts <- counts[-(which(rownames(counts) %in% c('HBB','HBA1','HBA2','HBG2','HBG1','HBD'))),]
obj_new <- subset(data_RNPm, features = rownames(counts))

data_RNP.list <- SplitObject(obj_new, split.by = "orig.ident")


data_RNP.list <- lapply(X = data_RNP.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})



# select features that are repeatedly variable across datasets for integration
features_RNP <- SelectIntegrationFeatures(object.list = data_RNP.list)

anchors_RNP <- FindIntegrationAnchors(object.list = data_RNP.list, anchor.features = features_RNP)

data_RNP_int_seurat_no_HBBs <- IntegrateData(anchorset = anchors_RNP)

# UMAP and DimPlot
data_RNP_int_seurat_no_HBBs <- ScaleData(data_RNP_int_seurat_no_HBBs, verbose = FALSE)
data_RNP_int_seurat_no_HBBs <- RunPCA(data_RNP_int_seurat_no_HBBs, npcs = 30, verbose = FALSE)
data_RNP_int_seurat_no_HBBs <- RunUMAP(data_RNP_int_seurat_no_HBBs, reduction = "pca", dims = 1:30)
data_RNP_int_seurat_no_HBBs <- FindNeighbors(data_RNP_int_seurat_no_HBBs, reduction = "pca", dims = 1:30)
data_RNP_int_seurat_no_HBBs <- FindClusters(data_RNP_int_seurat_no_HBBs, resolution = 0.5)

p1 <- DimPlot(data_RNP_int_seurat_no_HBBs, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_RNP_int_seurat_no_HBBs, reduction = "umap", label = TRUE, repel = TRUE)
data_RNP_int_seurat_no_HBBs_dimplot <- p1 + p2


p1 <- DimPlot(data_RNP_int_seurat_no_HBBs, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("#edae49","#d1495b","#00798c"))
p2 <- DimPlot(data_RNP_int_seurat_no_HBBs, reduction = "umap", label = TRUE, repel = TRUE)
data_RNP_int_seurat_no_HBBs_dimplot <- p1 + p2

#Construct monocle cds
cds_RNP_int_seurat <- newCellDataSet(data,
                                     phenoData = pd,
                                     featureData = fd,
                                     expressionFamily = uninormal())

cds_RNP_int_seurat <- estimateSizeFactors(cds_RNP_int_seurat)

cds_RNP_int_seurat <- classify_cells(cds_RNP_int_seurat, Blood_classifier_BM5,
                                     db = org.Hs.eg.db,
                                     cluster_extend = TRUE,
                                     cds_gene_id_type = "SYMBOL")

data_RNP_int_seurat$garnett_cluster <- cds_RNP_int_seurat@phenoData@data$garnett_cluster
data_RNP_int_seurat$cell_type <- cds_RNP_int_seurat@phenoData@data$cell_type
data_RNP_int_seurat$cluster_ext_type <- cds_RNP_int_seurat@phenoData@data$cluster_ext_type
data_RNP_int_seurat@meta.data$cell_type <- factor(x = data_RNP_int_seurat@meta.data$cell_type, levels = c("BasoE/ProE","early-PolyE","late-PolyE","early-OrthoE","late-OrthoE","Unknown"))

DimPlot(data_RNP_int_seurat,
        group.by = "cell_type",
        cols = c("red","green","purple","blue","orange","pink"),
        pt.size = 1)

FeaturePlot(data_RNP_int_seurat,
            features = "HBB",
            pt.size = 1,
            cols = c("lightgrey","red"))


# All
data_all.list <- SplitObject(data_allm, split.by = "orig.ident")


data_all.list <- lapply(X = data_all.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

# select features that are repeatedly variable across datasets for integration
features_all <- SelectIntegrationFeatures(object.list = data_all.list)

anchors_all <- FindIntegrationAnchors(object.list = data_all.list, anchor.features = features_all)

data_all_int_seurat <- IntegrateData(anchorset = anchors_all)


saveRDS(data_T1_int_seurat,file = '/home/ming/Desktop/scHBB/data_T1_int_seurat.rds')
saveRDS(data_T3_int_seurat,file = '/home/ming/Desktop/scHBB/data_T3_int_seurat.rds')
saveRDS(data_UT_int_seurat,file = '/home/ming/Desktop/scHBB/data_UT_int_seurat.rds')
saveRDS(data_RNP_int_seurat,file = '/home/ming/Desktop/scHBB/data_RNP_int_seurat.rds')


############################## Harmony ##############################

# T1
data_T1_int_harmony <- data_T1m

data_T1_int_harmony  <- FindVariableFeatures(data_T1_int_harmony, nfeatures = 3000) %>%
                        ScaleData() %>%
                        RunPCA(npcs = 50)

data_T1_int_harmony <- RunHarmony(data_T1_int_harmony, group.by.vars = "orig.ident", dims.use = 1:20, max.iter.harmony = 50)
data_T1_int_harmony <- RunUMAP(data_T1_int_harmony, reduction = "harmony", dims = 1:20)
data_T1_int_harmony <- FindNeighbors(data_T1_int_harmony, reduction = "harmony", dims = 1:20) %>% FindClusters(resolution = 0.6)

p1 <- DimPlot(data_T1_int_harmony, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_T1_int_harmony, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1)
data_T1_int_harmony_dimplot <- p1 + p2

FeaturePlot(data_T1_int_harmony,
            features = "HBB",
            pt.size = 1,
            cols = c("lightgrey","red"))

# UT
data_UT_int_harmony <- data_UTm

data_UT_int_harmony  <- FindVariableFeatures(data_UT_int_harmony, nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50)

data_UT_int_harmony <- RunHarmony(data_UT_int_harmony, group.by.vars = "orig.ident", dims.use = 1:20, max.iter.harmony = 50)
data_UT_int_harmony <- RunUMAP(data_UT_int_harmony, reduction = "harmony", dims = 1:20)
data_UT_int_harmony <- FindNeighbors(data_UT_int_harmony, reduction = "harmony", dims = 1:20) %>% FindClusters(resolution = 0.6)

p1 <- DimPlot(data_UT_int_harmony, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_UT_int_harmony, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1)
data_UT_int_harmony_dimplot <- p1 + p2

FeaturePlot(data_UT_int_harmony,
            features = "HBB",
            pt.size = 1,
            cols = c("lightgrey","red"))

# T3
data_T3_int_harmony <- data_T3m

data_T3_int_harmony  <- FindVariableFeatures(data_T3_int_harmony, nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50)

data_T3_int_harmony <- RunHarmony(data_T3_int_harmony, group.by.vars = "orig.ident", dims.use = 1:20, max.iter.harmony = 50)
data_T3_int_harmony <- RunUMAP(data_T3_int_harmony, reduction = "harmony", dims = 1:20)
data_T3_int_harmony <- FindNeighbors(data_T3_int_harmony, reduction = "harmony", dims = 1:20) %>% FindClusters(resolution = 0.6)

p1 <- DimPlot(data_T3_int_harmony, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_T3_int_harmony, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1)
data_T3_int_harmony_dimplot <- p1 + p2

FeaturePlot(data_T3_int_harmony,
            features = "HBB",
            pt.size = 1,
            cols = c("lightgrey","red"))

## cell annotation
data <- as(as.matrix(data_T3_int_harmony@assays$RNA@data), 'sparseMatrix')

pd <- new('AnnotatedDataFrame', data = data_T3_int_harmony@meta.data)

fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)

#Construct monocle cds
cds_T3_int_harmony <- newCellDataSet(data,
                                    phenoData = pd,
                                    featureData = fd,
                                    expressionFamily = uninormal())

cds_T3_int_harmony <- estimateSizeFactors(cds_T3_int_harmony)

cds_T3_int_harmony <- classify_cells(cds_T3_int_harmony, Blood_classifier_BM5,
                                    db = org.Hs.eg.db,
                                    cluster_extend = TRUE,
                                    cds_gene_id_type = "SYMBOL")

data_T3_int_harmony$garnett_cluster <- cds_T3_int_harmony@phenoData@data$garnett_cluster
data_T3_int_harmony$cell_type <- cds_T3_int_harmony@phenoData@data$cell_type
data_T3_int_harmony$cluster_ext_type <- cds_T3_int_harmony@phenoData@data$cluster_ext_type
data_T3_int_harmony@meta.data$cell_type <- factor(x = data_T3_int_harmony@meta.data$cell_type, levels = c("BasoE/ProE","early-PolyE","late-PolyE","early-OrthoE","late-OrthoE","Unknown"))

DimPlot(data_T3_int_harmony,
        group.by = "cell_type",
        cols = c("red","green","purple","blue","orange","pink"),
        pt.size = 1)

data_T3_int_harmony$merged_cluster <- data_T3@meta.data$seurat_clusters
data_T3_int_harmony$merged_cluster[data_T3_int_harmony$merged_cluster == 1] <- 10
data_T3_int_harmony$merged_cluster[data_T3_int_harmony$merged_cluster == 0] <- 1
data_T3_int_harmony$merged_cluster[data_T3_int_harmony$merged_cluster != 1 & data_T3_int_harmony$merged_cluster != 9] <- 0

DimPlot(data_T3_int_harmony,
        group.by = "merged_cluster",
        pt.size = 1)



# RNP
data_RNP_int_harmony <- data_RNPm

data_RNP_int_harmony  <- FindVariableFeatures(data_RNP_int_harmony, nfeatures = 3000) %>%
  ScaleData() %>%
  RunPCA(npcs = 50)

data_RNP_int_harmony <- RunHarmony(data_RNP_int_harmony, group.by.vars = "orig.ident", dims.use = 1:20, max.iter.harmony = 50)
data_RNP_int_harmony <- RunUMAP(data_RNP_int_harmony, reduction = "harmony", dims = 1:20)
data_RNP_int_harmony <- FindNeighbors(data_RNP_int_harmony, reduction = "harmony", dims = 1:20) %>% FindClusters(resolution = 0.6)

p1 <- DimPlot(data_RNP_int_harmony, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_RNP_int_harmony, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1)
data_RNP_int_harmony_dimplot <- p1 + p2

FeaturePlot(data_RNP_int_harmony,
            features = "HBB",
            pt.size = 1,
            cols = c("lightgrey","red"))


data_RNP_int_harmony$merged_cluster <- data_RNP@meta.data$seurat_clusters
data_RNP_int_harmony$merged_cluster[data_RNP_int_harmony$merged_cluster != 2 & data_RNP_int_harmony$merged_cluster != 7] <- 0

DimPlot(data_RNP_int_harmony,
        group.by = "merged_cluster",
        pt.size = 1)



saveRDS(data_T1_int_harmony,file = '/home/ming/Desktop/scHBB/data_T1_int_harmony.rds')
saveRDS(data_T3_int_harmony,file = '/home/ming/Desktop/scHBB/data_T3_int_harmony.rds')
saveRDS(data_UT_int_harmony,file = '/home/ming/Desktop/scHBB/data_UT_int_harmony.rds')
saveRDS(data_RNP_int_harmony,file = '/home/ming/Desktop/scHBB/data_RNP_int_harmony.rds')


############################## LIGER ##############################

# T1
data_T1_int_liger <- FindVariableFeatures(data_T1m, nfeatures = 3000)
data_T1_int_liger <- ScaleData(data_T1_int_liger, split.by = "orig.ident", do.center = FALSE)
data_T1_int_liger <- RunOptimizeALS(data_T1_int_liger, k = 20, lambda = 5, split.by = "orig.ident")
data_T1_int_liger <- RunQuantileAlignSNF(data_T1_int_liger, split.by = "orig.ident")
data_T1_int_liger <- RunUMAP(data_T1_int_liger, dims = 1:ncol(data_T1_int_liger[["iNMF"]]), reduction = "iNMF")
data_T1_int_liger <- FindNeighbors(data_T1_int_liger, reduction = "iNMF", dims = 1:ncol(Embeddings(data_T1_int_liger, "iNMF"))) %>%
  FindClusters(resolution = 0.6)

p1 <- DimPlot(data_T1_int_liger, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_T1_int_liger, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1)
data_T1_int_liger_dimplot <- p1 + p2

# T3
data_T3_int_liger <- FindVariableFeatures(data_T3m, nfeatures = 3000)
data_T3_int_liger <- ScaleData(data_T3_int_liger, split.by = "orig.ident", do.center = FALSE)
data_T3_int_liger <- RunOptimizeALS(data_T3_int_liger, k = 20, lambda = 5, split.by = "orig.ident")
data_T3_int_liger <- RunQuantileAlignSNF(data_T3_int_liger, split.by = "orig.ident")
data_T3_int_liger <- RunUMAP(data_T3_int_liger, dims = 1:ncol(data_T3_int_liger[["iNMF"]]), reduction = "iNMF")
data_T3_int_liger <- FindNeighbors(data_T3_int_liger, reduction = "iNMF", dims = 1:ncol(Embeddings(data_T3_int_liger, "iNMF"))) %>%
  FindClusters(resolution = 0.6)

p1 <- DimPlot(data_T3_int_liger, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_T3_int_liger, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1)
data_T3_int_liger_dimplot <- p1 + p2


### MNN ###
# T1
data_T1_int_mnn <- data_T1m
data_T1_int_mnn_samples <- SplitObject(data_T1_int_mnn, "orig.ident")
data_T1_int_mnn_mnn <- RunFastMNN(data_T1_int_mnn_samples)
data_T1_int_mnn[['mnn']] <- CreateDimReducObject(Embeddings(data_T1_int_mnn_mnn, "mnn")[colnames(data_T1_int_mnn),], key="MNN_")
data_T1_int_mnn <- RunUMAP(data_T1_int_mnn, dims = 1:20, reduction = "mnn")
data_T1_int_mnn <- FindNeighbors(data_T1_int_mnn, reduction = "mnn", dims = 1:20) %>%
  FindClusters(resolution = 0.6)

p1 <- DimPlot(data_T1_int_mnn, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_T1_int_mnn, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1)
data_T3_int_mnn_dimplot <- p1 + p2

# T3
data_T3_int_mnn <- data_T3m
data_T3_int_mnn_samples <- SplitObject(data_T3_int_mnn, "orig.ident")
data_T3_int_mnn_mnn <- RunFastMNN(data_T3_int_mnn_samples)
data_T3_int_mnn[['mnn']] <- CreateDimReducObject(Embeddings(data_T3_int_mnn_mnn, "mnn")[colnames(data_T3_int_mnn),], key="MNN_")
data_T3_int_mnn <- RunUMAP(data_T3_int_mnn, dims = 1:20, reduction = "mnn")
data_T3_int_mnn <- FindNeighbors(data_T3_int_mnn, reduction = "mnn", dims = 1:20) %>%
  FindClusters(resolution = 0.6)

p1 <- DimPlot(data_T3_int_mnn, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_T3_int_mnn, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1)
data_T3_int_mnn_dimplot <- p1 + p2

### lima ###

### CSS ###

############################## TRAJACTORY ANALYSIS ##############################
#features <- SelectIntegrationFeatures(object.list = data_T3)
#anchors <- FindIntegrationAnchors(object.list = data_T3, anchor.features = features, reduction = "rpca")
#data <- IntegrateData(anchorset = anchors)

data_T3_int_seurat <- readRDS(file = "/home/ming/Desktop/scHBB/saved_sessions/data_T3_int_seurat_mac.rds")

# T3 merged
cds <- SeuratWrappers::as.cell_data_set(data_T3)
cds <- cluster_cells(cds)
plot_cells(cds, show_trajectory_graph = FALSE, color_cells_by = "partition")
cds <- learn_graph(cds, use_partition = FALSE)
cds <- order_cells(cds)
plot_cells(cds, color_cells_by = "pseudotime", label_branch_points = FALSE, label_leaves = FALSE)

# All merged
cds2 <- SeuratWrappers::as.cell_data_set(data_all)
cds2 <- cluster_cells(cds2)
plot_cells(cds2, show_trajectory_graph = FALSE, color_cells_by = "partition")
cds2 <- learn_graph(cds2, use_partition = FALSE)
cds2 <- order_cells(cds2)
plot_cells(cds2, color_cells_by = "pseudotime", label_branch_points = FALSE, label_leaves = FALSE)

# T3 seurat
cds_T3_int_seurat <- SeuratWrappers::as.cell_data_set(data_T3_int_seurat)
cds_T3_int_seurat <- cluster_cells(cds_T3_int_seurat)
plot_cells(cds_T3_int_seurat, show_trajectory_graph = FALSE, color_cells_by = "partition")
cds_T3_int_seurat <- learn_graph(cds_T3_int_seurat, use_partition = FALSE)
cds_T3_int_seurat <- order_cells(cds_T3_int_seurat)
plot_cells(cds_T3_int_seurat, color_cells_by = "pseudotime",
           label_branch_points = FALSE,
           label_leaves = TRUE,
           cell_size = 1,
           trajectory_graph_color = "red",
           trajectory_graph_segment_size = 1.5)

# T3 harmony
cds_T3_int_harmony <- SeuratWrappers::as.cell_data_set(data_T3_int_harmony)
cds_T3_int_harmony <- cluster_cells(cds_T3_int_harmony)
plot_cells(cds_T3_int_harmony, show_trajectory_graph = FALSE, color_cells_by = "partition")
cds_T3_int_harmony <- learn_graph(cds_T3_int_harmony, use_partition = FALSE)
cds_T3_int_harmony <- order_cells(cds_T3_int_harmony)
plot_cells(cds_T3_int_harmony, color_cells_by = "pseudotime",
           label_branch_points = FALSE,
           label_leaves = TRUE,
           cell_size = 1,
           trajectory_graph_color = "red",
           trajectory_graph_segment_size = 1.5)

# RNP seurat
cds_RNP_int_seurat <- SeuratWrappers::as.cell_data_set(data_RNP_int_seurat)
cds_RNP_int_seurat <- cluster_cells(cds_RNP_int_seurat)
plot_cells(cds_RNP_int_seurat, show_trajectory_graph = FALSE, color_cells_by = "partition")
cds_RNP_int_seurat <- learn_graph(cds_RNP_int_seurat, use_partition = FALSE)
cds_RNP_int_seurat <- order_cells(cds_RNP_int_seurat)
plot_cells(cds_RNP_int_seurat, color_cells_by = "pseudotime",
           label_branch_points = FALSE,
           label_leaves = TRUE,
           cell_size = 1,
           trajectory_graph_color = "red",
           trajectory_graph_segment_size = 1.5)

# RNP harmony
cds_RNP_int_harmony <- SeuratWrappers::as.cell_data_set(data_RNP_int_harmony)
cds_RNP_int_harmony <- cluster_cells(cds_RNP_int_harmony)
plot_cells(cds_RNP_int_harmony, show_trajectory_graph = FALSE, color_cells_by = "partition")
cds_RNP_int_harmony <- learn_graph(cds_RNP_int_harmony, use_partition = FALSE)
cds_RNP_int_harmony <- order_cells(cds_RNP_int_harmony)
plot_cells(cds_RNP_int_harmony, color_cells_by = "pseudotime",
           label_branch_points = FALSE,
           label_leaves = TRUE,
           cell_size = 1,
           trajectory_graph_color = "red",
           trajectory_graph_segment_size = 1.5)

############################## VISUALIZATION ######################

FeaturePlot(data, features  = "nCount_RNA", pt.size = 2.5)
FeaturePlot(data_T3, features  = "nFeature_RNA", pt.size = 1)

############################## CELL CLUSTER IDENTIFICATION ######################
#### Classfy the cell clusters using trained classifier
# convert seurat object to celldataset
#cds <- SeuratWrappers::as.cell_data_set(data_T1)
#cds <- cluster_cells(cds)

# T1 merged
cds_T1_merge <- as.CellDataSet(data_T1)

cds_T1_merge <- estimateSizeFactors(cds_T1_merge)

cds_T1_merge <- classify_cells(cds_T1_merge, Blood_classifier,
                               db = org.Hs.eg.db,
                               cluster_extend = TRUE,
                               cds_gene_id_type = "SYMBOL")
head(pData(cds_T1_merge))

table(cds_T1_merge@phenoData@data$cell_type)
table(cds_T1_merge@phenoData@data$cluster_ext_type)

# T3 merged
cds_T3_merge <- as.CellDataSet(data_T3)

cds_T3_merge <- estimateSizeFactors(cds_T3_merge)

cds_T3_merge <- classify_cells(cds_T3_merge, Blood_classifier,
                               db = org.Hs.eg.db,
                               cluster_extend = TRUE,
                               cds_gene_id_type = "SYMBOL")

table(cds_T3_merge@phenoData@data$cell_type)
table(cds_T3_merge@phenoData@data$cluster_ext_type)

# All merged
cds_all_merge <- as.CellDataSet(data_all)

cds_all_merge <- estimateSizeFactors(cds_all_merge)

cds_all_merge <- classify_cells(cds_all_merge, Blood_classifier,
                                db = org.Hs.eg.db,
                                cluster_extend = TRUE,
                                cds_gene_id_type = "SYMBOL")

table(cds_all_merge@phenoData@data$cell_type)
table(cds_all_merge@phenoData@data$cluster_ext_type)


# UT 3

data_UT_T3s < RunPCA(data_UT_T3s, features = rownames(data_UT_T3s))
data_UT_T3s <- FindNeighbors(data_UT_T3s, dims = 1:10)
data_UT_T3s <- FindClusters(data_UT_T3s, resolution = 0.5)
data_UT_T3s <- RunUMAP(data_UT_T3s, dims = 1:10, reduction = 'pca')

cds_UT_T3 <- as.CellDataSet(data_UT_T3s)

cds_UT_T3 <- estimateSizeFactors(cds_UT_T3)

cds_UT_T3 <- classify_cells(cds_UT_T3, Blood_classifier_BM,
                            db = org.Hs.eg.db,
                            cluster_extend = TRUE,
                            cds_gene_id_type = "SYMBOL")


# T3 merge
cds_T3_merge <- as.CellDataSet(data_T3)

cds_T3_merge <- estimateSizeFactors(cds_T3_merge)

cds_T3_merge <- classify_cells(cds_T3_merge, Blood_classifier_BM5,
                               db = org.Hs.eg.db,
                               cluster_extend = TRUE,
                               cds_gene_id_type = "SYMBOL")

table(cds_T3_merge@phenoData@data$cell_type)
table(cds_T3_merge@phenoData@data$cluster_ext_type)


# convert back to seurat object
data_all_merge_ident <- as.Seurat(cds_all_merge, slot = "counts", assay = "RNA", verbose = TRUE)
#! it might be hard to re-convert the object, instead extract column with information from monocle/garnett to create a column for seurat

# T1 merge
data_T1$garnett_cluster <- cds_T1_merge@phenoData@data$garnett_cluster
data_T1$cell_type <- cds_T1_merge@phenoData@data$cell_type
data_T1$cluster_ext_type <- cds_T1_merge@phenoData@data$cluster_ext_type


DimPlot(data_T1,
        group.by = "cell_type",
        cols = c("red","blue","green","orange","purple","lightblue","pink","lightgreen","skyblue"))

# All merge
data_all$garnett_cluster <- cds_all_merge@phenoData@data$garnett_cluster
data_all$cell_type <- cds_all_merge@phenoData@data$cell_type
data_all$cluster_ext_type <- cds_all_merge@phenoData@data$cluster_ext_type


DimPlot(data_all,
        group.by = "cell_type",
        cols = c("red","blue","green","orange","purple","lightblue","pink","lightgreen","darkblue"))
DimPlot(data_all,
        split.by = "cell_type")

# UT 3
data_UT_T3s$garnett_cluster <- cds_UT_T3@phenoData@data$garnett_cluster
data_UT_T3s$cell_type <- cds_UT_T3@phenoData@data$cell_type
data_UT_T3s$cluster_ext_type <- cds_UT_T3@phenoData@data$cluster_ext_type

DimPlot(data_UT_T3s,
        group.by = "cell_type",
        cols = c("red","blue","green","orange","purple","lightblue","pink","lightgreen","skyblue"))

# T3 merge

data_T3$garnett_cluster <- cds_T3_merge@phenoData@data$garnett_cluster
data_T3$cell_type <- cds_T3_merge@phenoData@data$cell_type
data_T3$cluster_ext_type <- cds_T3_merge@phenoData@data$cluster_ext_type
data_T3@meta.data$cell_type <- factor(x = data_T3@meta.data$cell_type, levels = c("BasoE/ProE","early-PolyE","late-PolyE","early-OrthoE","late-OrthoE","Unknown"))

############################## CELL MARKER HEATMAP #################################
data.markers <- FindAllMarkers(data_T3, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
data.markers %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

data.markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) -> top10
DoHeatmap(data_T3, features = top10$gene)

data.markers <- FindAllMarkers(data_T3, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
data.markers %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

data.markers %>%
  group_by(cluster) %>%
  top_n(n = 30, wt = avg_log2FC) -> top30
DoHeatmap(data_T3, features = top30$gene)



data.markers <- FindAllMarkers(data_T1, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
data.markers %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

data.markers %>%
  group_by(cluster) %>%
  top_n(n = 30, wt = avg_log2FC) -> top30
DoHeatmap(data_T1, features = top30$gene)
############################## CELL CYCLE ANALYSIS #################################

s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

data_T3 <- CellCycleScoring(data_T3, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

############################## VISUALIZATION #################################
DimPlot(data_T3,
        reduction = "umap",
        group.by = "seurat_clusters",
        pt.size = 1)
DimPlot(data_T3,
        reduction = "umap",
        group.by = "garnett_cluster",
        pt.size = 1)
DimPlot(data_T3,
        group.by = "cell_type",
        cols = c("red","green","purple","blue","orange","pink"),
        pt.size = 1)
#cols = c("red","blue","green","orange","purple","lightblue","pink","lightgreen","darkblue"),
DimPlot(data_T3,
        split.by = "cell_type",
        pt.size = 1)
DimPlot(data_T3,
        group.by = "orig.ident",
        pt.size = 1)
DimPlot(data_T3,
        reduction = 'umap',
        group.by = 'Phase',
        pt.size = 1)
FeaturePlot(data_T3,
            features = "percent.mt",
            pt.size = 1)
FeaturePlot(data_T3,
            features = c("HBB","TFRC", "HBG1", "HBG2", "HBA1", "HBA2", "CA1", "HBD", "GYPC"),
            pt.size = 1)



VlnPlot(data_T3, features =  "HBB",
        pt.size = 0.5,
        group.by = "cell_type")
#            order = c("BasoE/ProE","early-PolyE","late-PolyE","early-OrthoE","late-OrthoE","RBC","Unknown")
FeaturePlot(data_T3,
            features = "HBB",
            pt.size = 1,
            cols = c("red", "lightgrey"))


################## DEG ANALYSIS ######################
avg_HBB_genotype <- AverageExpression(
  data_T3,
  features = "HBB",
  return.seurat = FALSE,
  group.by = "Genotype_group",
  add.ident = NULL,
  slot = "data",
  verbose = TRUE)

ggplot(data=avg_HBB_genotype$RNA) +
  geom_bar(stat="identity", fill="steelblue")






###################### GENE SET ANALYSIS ####################

# https://www.biostars.org/p/494567/
# https://sib-swiss.github.io/single-cell-training/2021.11/day3/enrichment_analysis/

data.markers_T3_seurat <- FindAllMarkers(data_T3_int_seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
data.markers_T3_seurat %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

AC_up_DEG <- subset(data.markers_T3_seurat,
                    data.markers_T3_seurat$avg_log2FC > 0 &
                      data.markers_T3_seurat$p_val_adj < 0.05)

deg.ls <- split(rownames(AC_up_DEG), f = AC_up_DEG$cluster)

i = 0
for (x in deg.ls) {
  nam <- paste("AC_up_genes_", i, sep = "")
  assign(nam, x)

  nam2 <- paste("AC_GO_", i, sep = "")
  y <- clusterProfiler::enrichGO(x, # vector of up regulated genes
                                 "org.Hs.eg.db", # orgdb= package that contains gene label types correspondances
                                 keyType = "SYMBOL", # indicate that genes are labeled using symbols
                                 ont = "BP") # which of the GO categories to test, here the "Biological Processes") # exclude gene sets that contain less than 50 genes
  assign(nam2, y)
  i = i + 1
}

# cluster 3,4 & 8 are special
# cluster 8 has too few genes

AC_GO_3 <- clusterProfiler::enrichGO(AC_up_genes_3, # vector of up regulated genes
                               "org.Hs.eg.db", # orgdb= package that contains gene label types correspondances
                               keyType = "SYMBOL", # indicate that genes are labeled using symbols
                               ont = "BP") # which of the GO categories to test, here the "Biological Processes") # exclude gene sets that contain less than 50 genes


Dotplot_0 <- dotplot(AC_GO_0, showCategory=15)
Emapplot_0 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_0),
                              showCategory = 15, cex_label_category = 1)
GO_plot_0 <- Dotplot_0 + Emapplot_0

Dotplot_1 <- dotplot(AC_GO_1, showCategory=15)
Emapplot_1 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_1),
                                   showCategory = 15, cex_label_category = 1)
GO_plot_1 <- Dotplot_1 + Emapplot_1

Dotplot_2 <- dotplot(AC_GO_2, showCategory=15)
Emapplot_2 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_2),
                                   showCategory = 15, cex_label_category = 1)
GO_plot_2 <- Dotplot_2 + Emapplot_2

#Dotplot_3 <- dotplot(AC_GO_3, showCategory=15)
#Emapplot_3 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_3),
#                                   showCategory = 15, cex_label_category = 1)

#Dotplot_4 <- dotplot(AC_GO_4, showCategory=15)
#Emapplot_4 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_4),
#                                   showCategory = 15, cex_label_category = 1)

Dotplot_5 <- dotplot(AC_GO_5, showCategory=15)
Emapplot_5 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_5),
                                   showCategory = 15, cex_label_category = 1)
GO_plot_5 <- Dotplot_5 + Emapplot_5

Dotplot_6 <- dotplot(AC_GO_6, showCategory=15)
Emapplot_6 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_6),
                                   showCategory = 15, cex_label_category = 1)
GO_plot_6 <- Dotplot_6 + Emapplot_6

Dotplot_7 <- dotplot(AC_GO_7, showCategory=15)
Emapplot_7 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_7),
                                   showCategory = 15, cex_label_category = 1)
GO_plot_7 <- Dotplot_7 + Emapplot_7

Dotplot_9 <- dotplot(AC_GO_9, showCategory=15)
Emapplot_9 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_9),
                                   showCategory = 15, cex_label_category = 1)
GO_plot_9 <- Dotplot_9 + Emapplot_9

Dotplot_10 <- dotplot(AC_GO_10, showCategory=15)
Emapplot_10 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_10),
                                   showCategory = 15, cex_label_category = 1)
GO_plot_10 <- Dotplot_10 + Emapplot_10

Dotplot_11 <- dotplot(AC_GO_11, showCategory=15)
Emapplot_11 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_11),
                                   showCategory = 15, cex_label_category = 1)
GO_plot_11 <- Dotplot_11 + Emapplot_11

DimPlot(data_T3_int_seurat, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1, label.color = "black", label.size = 10)

# 1 & 9

# RNP clusters 0, 3, 8 -> 0, 1, 4
DimPlot(data_RNP_int_seurat, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1, label.color = "black", label.size = 10)
DimPlot(data_T1_int_seurat, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1, label.color = "black", label.size = 10)

data.markers_T1_seurat <- FindAllMarkers(data_T1_int_seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
data.markers_T1_seurat %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

AC_up_DEG_T1 <- subset(data.markers_T1_seurat,
                    data.markers_T1_seurat$avg_log2FC > 0 &
                      data.markers_T1_seurat$p_val_adj < 0.05)

deg.ls_T1 <- split(rownames(AC_up_DEG_T1), f = AC_up_DEG_T1$cluster)

AC_GO_T1_0 <- clusterProfiler::enrichGO(deg.ls_T1$"0", # vector of up regulated genes
                                     "org.Hs.eg.db", # orgdb= package that contains gene label types correspondances
                                     keyType = "SYMBOL", # indicate that genes are labeled using symbols
                                     ont = "BP") # which of the GO categories to test, here the "Biological Processes") # exclude gene sets that contain less than 50 genes

AC_GO_T1_1 <- clusterProfiler::enrichGO(deg.ls_T1$"1", # vector of up regulated genes
                                        "org.Hs.eg.db", # orgdb= package that contains gene label types correspondances
                                        keyType = "SYMBOL", # indicate that genes are labeled using symbols
                                        ont = "BP") # which of the GO categories to test, here the "Biological Processes") # exclude gene sets that contain less than 50 genes

AC_GO_T1_4 <- clusterProfiler::enrichGO(deg.ls_T1$"4", # vector of up regulated genes
                                        "org.Hs.eg.db", # orgdb= package that contains gene label types correspondances
                                        keyType = "SYMBOL", # indicate that genes are labeled using symbols
                                        ont = "BP") # which of the GO categories to test, here the "Biological Processes") # exclude gene sets that contain less than 50 genes

AC_GO_T1_3 <- clusterProfiler::enrichGO(deg.ls_T1$"3", # vector of up regulated genes
                                        "org.Hs.eg.db", # orgdb= package that contains gene label types correspondances
                                        keyType = "SYMBOL", # indicate that genes are labeled using symbols
                                        ont = "BP") # which of the GO categories to test, here the "Biological Processes") # exclude gene sets that contain less than 50 genes


Dotplot_T1_0 <- dotplot(AC_GO_T1_0, showCategory=15)
Emapplot_T1_0 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_T1_0),
                                   showCategory = 15, cex_label_category = 1)
GO_plot_T1_0 <- Dotplot_T1_0 + Emapplot_T1_0

Dotplot_T1_1 <- dotplot(AC_GO_T1_1, showCategory=15)
Emapplot_T1_1 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_T1_1),
                                      showCategory = 15, cex_label_category = 1)
GO_plot_T1_1 <- Dotplot_T1_1 + Emapplot_T1_1

Dotplot_T1_4 <- dotplot(AC_GO_T1_4, showCategory=15)
Emapplot_T1_4 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_T1_4),
                                      showCategory = 15, cex_label_category = 1)
GO_plot_T1_4 <- Dotplot_T1_4 + Emapplot_T1_4

Dotplot_T1_3 <- dotplot(AC_GO_T1_3, showCategory=15)
Emapplot_T1_3 <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_T1_3),
                                      showCategory = 15, cex_label_category = 1)
GO_plot_T1_3 <- Dotplot_T1_3 + Emapplot_T1_3

# T3 merged
data.markers_T3 <- FindAllMarkers(data_T3, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
data.markers_T3 %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)

AC_up_DEG <- subset(data.markers_T3,
                    data.markers_T3$avg_log2FC > 0 &
                      data.markers_T3$p_val_adj < 0.05)

deg.ls_T3 <- split(rownames(AC_up_DEG), f = AC_up_DEG$cluster)

DimPlot(data_T3, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1, label.color = "black", label.size = 10)

genes <- deg.ls_T3$'0'

AC_GO_0_T3m <- clusterProfiler::enrichGO(genes, # vector of up regulated genes
                                     "org.Hs.eg.db", # orgdb= package that contains gene label types correspondances
                                     keyType = "SYMBOL", # indicate that genes are labeled using symbols
                                     ont = "BP") # which of the GO categories to test, here the "Biological Processes") # exclude gene sets that contain less than 50 genes


Dotplot_0_T3m <- dotplot(AC_GO_0_T3m, showCategory=15)
Emapplot_0_T3m <- enrichplot::emapplot(enrichplot::pairwise_termsim(AC_GO_0_T3m),
                                   showCategory = 15, cex_label_category = 1)
GO_plot_0_T3m <- Dotplot_0_T3m + Emapplot_0_T3m

FeaturePlot(data_T3_int_seurat, features = "percent.mt",pt.size = 1, cols = c("grey","red"))
FeaturePlot(data_T1_int_seurat, features = "percent.mt",pt.size = 1, cols = c("grey","red"))
FeaturePlot(data_UT_int_seurat, features = "percent.mt",pt.size = 1, cols = c("grey","red"))
### SCENIC ###

############################## SAVE RDS ######################
saveRDS(data_T1, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_T1_transcriptome.rds")
saveRDS(data_T3, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_T3_transcriptome.rds")
saveRDS(data_all, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_All_transcriptome.rds")
saveRDS(data_UT, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_UT_transcriptome.rds")
saveRDS(data_RD, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RD_transcriptome.rds")
saveRDS(data_RNP, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_RNP_transcriptome.rds")
saveRDS(data_T1_int, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_T1_int_transcriptome.rds")
saveRDS(data_T3_int, file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/scHBB_T3_int_transcriptome.rds")

############################## SAVE TABLES ######################
write.csv(top30,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB_T3top30.csv")
write.csv(Blood_garnett_sample_sheet,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/MarkerGene_Blood_cells_Garnett.txt",
          quote = FALSE)


############################## BACKUP CODES #######################
# manually convert seurat to cds
counts <- Seurat_object@assays$RNA@data
pd <- data.frame(colnames(counts))
rownames(pd) <- pd$colnames.counts.
colnames(pd)[1] = "CellName"
fd <- data.frame(rownames(counts))
rownames(fd) <- fd$rownames.counts.
colnames(fd)[1] = "gene_short_name"

pd <- new("AnnotatedDataFrame", data = pd)
fd <- new("AnnotatedDataFrame", data = fd)

cds <- newCellDataSet(counts, phenoData = pd, featureData = fd)

cth <- newCellTypeHierarchy()

P2ry12_id <- row.names(subset(fData(cds), gene_short_name == "P2ry12"))
Trem2_id <- row.names(subset(fData(cds), gene_short_name == "Trem2"))

cth <- addCellType(cth, "Homeostatic_Microglia", classify_func =
                     function(x) { x[P2ry12_id,] >= 1})
cth <- addCellType(cth, "Not_Homeostatic_Microglia", classify_func =
                     function(x) { x[P2ry12_id,] < 1})

cds <- classifyCells(cds, cth, 0.1)

cds <- clusterCells(cds)
sep = "\t")


# another way of seurat -> CDS
### Building the necessary parts for a basic cds

# part one, gene annotations

gene_annotation <- as.data.frame(rownames(seurat@reductions[["pca"]]@feature.loadings), row.names = rownames(seurat@reductions[["pca"]]@feature.loadings))
colnames(gene_annotation) <- "gene_short_name"

# part two, cell information

cell_metadata <- as.data.frame(seurat@assays[["RNA"]]@counts@Dimnames[[2]], row.names = seurat@assays[["RNA"]]@counts@Dimnames[[2]])
colnames(cell_metadata) <- "barcode"

# part three, counts sparse matrix

New_matrix <- seurat@assays[["RNA"]]@counts
New_matrix <- New_matrix[rownames(seurat@reductions[["pca"]]@feature.loadings), ]
expression_matrix <- New_matrix


### Construct the basic cds object

cds_from_seurat <- new_cell_data_set(expression_matrix,
                                     cell_metadata = cell_metadata,
                                     gene_metadata = gene_annotation)

# T1
data_T1_int <- ScaleData(data_T1_int, verbose = FALSE)
data_T1_int <- RunPCA(data_T1_int, npcs = 30, verbose = FALSE)
data_T1_int <- RunUMAP(data_T1_int, reduction = "pca", dims = 1:30)
data_T1_int <- FindNeighbors(data_T1_int, reduction = "pca", dims = 1:30)
data_T1_int <- FindClusters(data_T1_int, resolution = 0.5)

p1 <- DimPlot(data_T1_int, reduction = "umap", group.by = "orig.ident")
p2 <- DimPlot(data_T1_int, reduction = "umap", label = TRUE, repel = TRUE)
p1 + p2



# T3
data_T3_int <- ScaleData(data_T3_int, verbose = FALSE)
data_T3_int <- RunPCA(data_T3_int, npcs = 30, verbose = FALSE)
data_T3_int <- RunUMAP(data_T3_int, reduction = "pca", dims = 1:30)
data_T3_int <- FindNeighbors(data_T3_int, reduction = "pca", dims = 1:30)
data_T3_int <- FindClusters(data_T3_int, resolution = 0.5)

p1 <- DimPlot(data_T3_int, reduction = "umap", group.by = "orig.ident")
p2 <- DimPlot(data_T3_int, reduction = "umap", label = TRUE, repel = TRUE)
p1 + p2
p3 <- DimPlot(data_T3_int, reduction = "umap", label = TRUE, repel = TRUE, split.by = "orig.ident")




# All
data_all_int <- ScaleData(data_all_int, verbose = FALSE)
data_all_int <- RunPCA(data_all_int, npcs = 30, verbose = FALSE)
data_all_int <- RunUMAP(data_all_int, reduction = "pca", dims = 1:30)
data_all_int <- FindNeighbors(data_all_int, reduction = "pca", dims = 1:30)
data_all_int <- FindClusters(data_all_int, resolution = 0.5)

p1 <- DimPlot(data_all_int, reduction = "umap", group.by = "orig.ident")
p2 <- DimPlot(data_all_int, reduction = "umap", label = TRUE, repel = TRUE)
p3 <- DimPlot(data_all_int, reduction = "umap", label = TRUE, repel = TRUE, split.by = "orig.ident")
p1 + p2



# UT
data_UT_int <- ScaleData(data_UT_int, verbose = FALSE)
data_UT_int <- RunPCA(data_UT_int, npcs = 30, verbose = FALSE)
data_UT_int <- RunUMAP(data_UT_int, reduction = "pca", dims = 1:30)
data_UT_int <- FindNeighbors(data_UT_int, reduction = "pca", dims = 1:30)
data_UT_int <- FindClusters(data_UT_int, resolution = 0.5)

p1 <- DimPlot(data_UT_int, reduction = "umap", group.by = "orig.ident")
p2 <- DimPlot(data_UT_int, reduction = "umap", label = TRUE, repel = TRUE)
p3 <- DimPlot(data_UT_int, reduction = "umap", label = TRUE, repel = TRUE, split.by = "orig.ident")
p1 + p2 + p3




