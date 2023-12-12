# Enter commands in R (or R studio, if installed)
install.packages('Seurat')

# install.packages('dplyr')
# install.packages('patchwork')

library(Seurat)
library(dplyr)
library(patchwork)

pbmc.data <- Read10X(data.dir = "/Users/mingmingcao/Desktop/scRNAseq/Seurat/Guided_Clustering_Tutorial/")

pbmc <- CreateSeuratObject(counts = pbmc.data, project = "pbmc3k", min.cells = 3, min.features = 200)