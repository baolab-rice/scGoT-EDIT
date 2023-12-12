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


# A list of cell cycle markers, from Tirosh et al, 2015, is loaded with Seurat.  We can
# segregate this list into markers of G2/M phase and markers of S phase
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

# Create our Seurat object and complete the initialization steps
#data<-Read10X("C:/Users/egreenwood7/Desktop/eCROP/2020_published_data/Ruoyu_data/take2/data2")
data<- Read10X("/Users/mingmingcao/Desktop/scRNAseq/20220201_scRNAseq/analysis/M04808_lib1/outs/filtered_feature_bc_matrix")
#rm(data1)
data <- CreateSeuratObject(counts = data, min.cells = 6, min.features = 200)

barcodes <- read.table("/Users/mingmingcao/Desktop/scRNAseq/20220201_scRNAseq/analysis/M04808_lib1/outs/filtered_feature_bc_matrix/barcodes.tsv.gz")

#QC Calculate the percentage of all counts that belong to a given set of features
## pattern A regex pattern to match features against 
#? why MT here
data[["percent.mt"]] <- PercentageFeatureSet(data, pattern = "^MT")

# Visualize QC metrics as a violin plot
VlnPlot(data, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# FeatureScatter is typically used to visualize feature-feature relationships, but can be used
# for anything calculated by the object, i.e. columns in object metadata, PC scores etc.
plot1 <- FeatureScatter(data, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(data, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

#Final QC step; filter out 'bad' cells (recommend picking cutoffs that make sense for your data based on above PC and violin plots)
## How to make sense on violin plot
data <- subset(data, subset = nFeature_RNA > 200 & nFeature_RNA < 2200 & percent.mt < 15)
data <- NormalizeData(data, normalization.method = "LogNormalize", scale.factor = 1000)
data <- FindVariableFeatures(data, selection.method = "vst", nfeatures = 200)

####
# Identify the 10 most highly variable genes
top20 <- head(VariableFeatures(data), 20)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(data)
plot2 <- LabelPoints(plot = plot1, points = top20, repel=T, max.overlaps = Inf)
plot1 + plot2
plot2
rm(plot1)
rm(plot2)

#scale data
data <- ScaleData(data, features = rownames(data))

data_ori <- data
#############################   HYPOTHESIS TESTING   ###########################
#rm(data1)
GENE="rs2100001-gene"
TARGET='PTGER4'

GENE="rs10248903-gene"
TARGET='FIGNL1'
#GENE="No-control-gene"
#TARGET='TUBB'

EXPR = GetAssayData(object=data, assay="RNA",slot="data")[GENE,]
EXPR_target = GetAssayData(object=data, assay="RNA",slot="data")[TARGET,]
EXPR_target_df = data.frame(EXPR_target)
EXPR_df=data.frame(EXPR, EXPR_target)
rm(EXPR)
rm(EXPR_target)


#####################
df_nogRNA <- EXPR_df %>%
  filter(EXPR == 0)%>%
  select(EXPR_target)
df_gRNA <- EXPR_df %>%
  filter(EXPR != 0)%>%
  select(EXPR_target)

test <- df_gRNA %>%
  filter(EXPR_target > 0)
mean(test$EXPR_target)

#student t test
t.test(df_nogRNA, df_gRNA, alterntive= c("two.sided"), paired=FALSE, conf.level = 0.95)$p.value


################################    PCA       #################################
#run PCA #print 20 componenets
data <- RunPCA(data, features = VariableFeatures(data), ndims.print = 20, nfeatures.print = 20)
#visualize component of interest in a heat map
DimHeatmap(data, dims = c(8, 10))

# NOTE: This process can take a long time for big datasets
# ElbowPlot() can be used to reduce computation time
data <- JackStraw(data, num.replicate = 100)
data <- ScoreJackStraw(data, dims = 1:20)

JackStrawPlot(data, dims = 1:20)
ElbowPlot(data)

############################ ADD CELL CYCLE INFORMATION  #######################
#assign cell cycle count
data <- CellCycleScoring(data, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)

# view cell cycle scores and phase assignments
head(data[[]])

#Visualize the distribution of cell cycle markers across
RidgePlot(data, features = c("ABI1"), ncol = 2)

# Running a PCA on cell cycle genes reveals, unsurprisingly, that cells separate entirely by
# phase
data <- RunPCA(data, features = c(s.genes, g2m.genes))
DimPlot(data)

#Cluster cells (definitely play around with the dimensions and resolution)
data1 <- FindNeighbors(object = data, dims = 1:20)
data1 <- FindClusters(object = data1 ,resolution = 0.5)

#data1$active.ident <- factor(data1$active.ident, levels = c("G1", "G2M", "S"))
#DimPlot(data1, split.by = "ident")

data1<- RunUMAP(data1, dims=1:20)
DimPlot(data1, reduction="umap", group.by = 'ident')

#visualize UMAP
DimPlot(data1,  label.size = 4,label = TRUE) 

####################### SUBSET DATA TO VISUALIZE  ##############################
#SUBSET
gRNA_expression = GetAssayData(object = data, assay = "RNA", slot = "data")["rs34746653-gene",]
pos_ids = names(which(gRNA_expression>0))
neg_ids = names(which(gRNA_expression==0))
pos_cells = subset(data,cells=pos_ids)
neg_cells = subset(data,cells=neg_ids)

#VISUALIZE
FeaturePlot(pos_cells,"rs2251039-gene")
FeaturePlot(neg_cells,"rs2251039-gene")
FeaturePlot(no_grna_cells,"rs2251039-gene")
VlnPlot(data, features='neg_ids, pos_ids',pt.size=0)
FeaturePlot(data1, features = c("CISD1", "DAP", "PARK7"))
FeaturePlot(data1, features = c("rs2251039-gene", "non-targeting-ctrl-1-gene"))
VlnPlot(M, features='FIGNL1', pt.size=0, cols = c('lightblue', 'red')) + geom_boxplot(color='black', fill='white',  width=0.1)

################################################################################
names <- data@assays[["RNA"]]@data@Dimnames[[1]]
names <- as.data.frame(names)

#subset part 2--> needed in order to run dotplot on 
GENE="rs10248903-gene"
EXPR = GetAssayData(object=data, assay="RNA",slot="data")[GENE,]
EXPR_df=data.frame(positive= EXPR > 0, negative = EXPR == 0)
M <- SetIdent(data, value = EXPR_df)

#perform differential gene expression analysis
deg2 <- FindMarkers(M, ident.1 = 'No guide', ident.2 = 'rs11006150 guide') #use defualt seurat settings

#Dotplot! Personal favorite for visualizing gene expression across clusters
DotPlot(object = M, features = c('PARK7', 'CXCL8'), cols = c("RdBu") ) + RotatedAxis()+ theme(axis.text.x = element_text(size = 8,face = "bold"))+ theme(axis.text.y.left = element_text(size = 9,face = "bold"))

################################################################################
## Testing in ABI1
GENE = "rs10829074_gene"
gRNA_expression = GetAssayData(object = data, slot = "data")["cas9-gene",]

# how many cells with a given gene
sum(GetAssayData(object = data, slot = "data")[GENE,]>0)
options(max.print=9999)

