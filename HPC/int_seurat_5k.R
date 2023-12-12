data_T3 <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/data_T3_merged.rds')

data_T3.list <- SplitObject(data_T3, split.by = "orig.ident")


data_T3.list <- lapply(X = data_T3.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 5000)
})

# select features that are repeatedly variable across datasets for integration
features_T3 <- SelectIntegrationFeatures(object.list = data_T3.list)

anchors_T3 <- FindIntegrationAnchors(object.list = data_T3.list, anchor.features = features_T3)

data_T3_int_seurat5k <- IntegrateData(anchorset = anchors_T3)

# UMAP and DimPlot
data_T3_int_seurat5k <- ScaleData(data_T3_int_seurat5k, verbose = FALSE)
data_T3_int_seurat5k <- RunPCA(data_T3_int_seurat5k, npcs = 30, verbose = FALSE)
data_T3_int_seurat5k <- FindNeighbors(data_T3_int_seurat5k, reduction = "pca", dims = 1:30)
data_T3_int_seurat5k <- FindClusters(data_T3_int_seurat5k, resolution = 0.5)
data_T3_int_seurat5k <- RunUMAP(data_T3_int_seurat5k, reduction = "pca", dims = 1:30)


# Cell trajectory
cds_T3_int_seurat5k <- SeuratWrappers::as.cell_data_set(data_T3_int_seurat5k)

## 2D
cds_T3_int_seurat5k <- cluster_cells(cds_T3_int_seurat5k)
plot_cells(cds_T3_int_seurat5k, show_trajectory_graph = FALSE, color_cells_by = "partition")
cds_T3_int_seurat5k <- learn_graph(cds_T3_int_seurat5k, use_partition = FALSE)
cds_T3_int_seurat5k <- order_cells(cds_T3_int_seurat5k)
plot_cells(cds_T3_int_seurat5k, color_cells_by = "pseudotime",
           label_branch_points = FALSE,
           label_leaves = TRUE,
           cell_size = 1,
           trajectory_graph_color = "red",
           trajectory_graph_segment_size = 1.5)
## 3D

cds_3d <- reduce_dimension(cds_T3_int_seurat5k, max_components = 3)
cds_3d <- cluster_cells(cds_3d)
cds_3d <- learn_graph(cds_3d)
cds_3d <- order_cells(cds_3d)

cds_3d_plot_obj5k <- plot_cells_3d(cds_3d, color_cells_by= "pseudotime")




# New T3 int seurat using disp selection mmethod
data_T3.list <- SplitObject(data_T3, split.by = "orig.ident")


data_T3.list <- lapply(X = data_T3.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "disp", nfeatures = 2000)
})

data_T3 <- FindVariableFeatures(data_T3, selection.method = "disp")
data_T3 <- FindVariableFeatures(data_T3, selection.method = "vst")
top50 <- head(VariableFeatures(data_T3), 50)

# select features that are repeatedly variable across datasets for integration
features_T3 <- SelectIntegrationFeatures(object.list = data_T3.list)

anchors_T3 <- FindIntegrationAnchors(object.list = data_T3.list, anchor.features = features_T3)

data_T3_int_seurat_new <- IntegrateData(anchorset = anchors_T3)

# UMAP and DimPlot
data_T3_int_seurat_new <- ScaleData(data_T3_int_seurat_new, verbose = FALSE)
data_T3_int_seurat_new <- RunPCA(data_T3_int_seurat_new, npcs = 30, verbose = FALSE)
data_T3_int_seurat_new <- FindNeighbors(data_T3_int_seurat_new, reduction = "pca", dims = 1:30)
data_T3_int_seurat_new <- FindClusters(data_T3_int_seurat_new, resolution = 0.5)
data_T3_int_seurat_new <- RunUMAP(data_T3_int_seurat_new, reduction = "pca", dims = 1:30)

p1 <- DimPlot(data_T3_int_seurat_new, reduction = "umap", group.by = "orig.ident")
p2 <- DimPlot(data_T3_int_seurat_new, reduction = "umap", label = TRUE, repel = TRUE)
p1 + p2

DimPlot(data_T3_int_seurat_new, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1, label.color = "black", label.size = 10)

cds <- SeuratWrappers::as.cell_data_set(data_T3_int_seurat_new)
cds <- cluster_cells(cds)
plot_cells(cds, show_trajectory_graph = FALSE, color_cells_by = "partition")
cds <- learn_graph(cds, use_partition = FALSE)
cds <- order_cells(cds)
plot_cells(cds, color_cells_by = "pseudotime", label_branch_points = FALSE, label_leaves = FALSE)

# Cell trajectory
cds_T3_int_seurat_disp <- SeuratWrappers::as.cell_data_set(data_T3_int_seurat_new)

## 2D
cds_T3_int_seurat_disp <- cluster_cells(cds_T3_int_seurat_disp)
plot_cells(cds_T3_int_seurat_disp, show_trajectory_graph = FALSE, color_cells_by = "partition")
cds_T3_int_seurat_disp <- learn_graph(cds_T3_int_seurat_disp, use_partition = FALSE)
cds_T3_int_seurat_disp <- order_cells(cds_T3_int_seurat_disp)
plot_cells(cds_T3_int_seurat_disp, color_cells_by = "pseudotime",
           label_branch_points = FALSE,
           label_leaves = TRUE,
           cell_size = 1,
           trajectory_graph_color = "red",
           trajectory_graph_segment_size = 1.5)
## 3D

cds_3d <- reduce_dimension(cds_T3_int_seurat_disp, max_components = 3)
cds_3d <- cluster_cells(cds_3d)
cds_3d <- learn_graph(cds_3d)
cds_3d <- order_cells(cds_3d)

cds_3d_plot_obj_disp <- plot_cells_3d(cds_3d, color_cells_by= "pseudotime")



### SAVE SEESIONS ###
saveRDS(data_T3_int_seurat_new, file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T3_int_seurat_disp.rds')
saveRDS(data_T3_int_seurat5k, file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T3_int_seurat5k.rds')
