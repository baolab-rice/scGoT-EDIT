############################## CELL CLUSTER IDENTIFICATION ######################
### ABC ###

data(query.exp)
dim(query.exp)
mapresult <- abcCellmap(queryData = query.exp)

Blood_ABC <- read.csv(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/ABC_umi_matrix_7551_cells.csv")



### Garnett ###

## Dataset 1: From Garnett database ##. X !!! Took too much memory, will try on BaoHPC

## The CellDataSet class

Blood_garnett_expr_matrix <- readRDS("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/garnett/gene_count_blood.RDS")
Blood_garnett_sample_sheet <- readRDS("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/garnett/df_cell_blood.RDS")
Blood_garnett_gene_annotation <- readRDS("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/garnett/df_gene_blood.RDS")

Blood_garnett_expr_matrix_half <- Blood_garnett_expr_matrix[, 1:30000]
Blood_garnett_sample_sheet_half <- Blood_garnett_sample_sheet[1:30000, ]

# Re-prepare the sample sheet as marker file

# Convert Ensemble IDs to gene symbols


# convert dgCMatrix to regular data frame
#Blood_garnett_expr_matrix_half_bk <- as.data.frame(Blood_garnett_expr_matrix_half)
#Ensemble_Ids <- rownames(Blood_garnett_expr_matrix_half)
#Ensemble_Ids <- gsub("\\.[0-9]*$", "", Ensemble_Ids)
#Blood_garnett_expr_matrix_half_bk <- mapIds(org.Hs.eg.db, keys = Ensemble_Ids, keytype = "ENSEMBL", column = "SYMBOL")

# convert Ensemble IDs from subversion to regular version
Ensemble_Ids <- gsub("\\.[0-9]*$", "", rownames(Blood_garnett_expr_matrix_half))
#SYMBOL_Ids <- mapIds(org.Hs.eg.db, keys = Ensemble_Ids, keytype = "ENSEMBL", column = "SYMBOL")
rownames(Blood_garnett_expr_matrix_half) <- paste(Ensemble_Ids, sep = "_")
rownames(Blood_garnett_sample_sheet_half) <- paste(Blood_garnett_sample_sheet_half$sample, sep = "_")

Emsemble_Ids_anno <- gsub("\\.[0-9]*$", "", rownames(Blood_garnett_gene_annotation))
rownames(Blood_garnett_gene_annotation) <- paste(Emsemble_Ids_anno, sep = "_")
Blood_garnett_gene_annotation$gene_id <- paste(Emsemble_Ids_anno, sep = "_")

# compack the files
pd <- new("AnnotatedDataFrame", data = Blood_garnett_sample_sheet_half)
fd <- new("AnnotatedDataFrame", data = Blood_garnett_gene_annotation)
Blood_garnett <- newCellDataSet(as.matrix(Blood_garnett_expr_matrix_half),
                                phenoData = pd, featureData = fd)

# generate size factors for normalization later
Blood_garnett <- estimateSizeFactors(Blood_garnett)

## Dataset 2:  ##

data_ABC <- read.csv("/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/ABC_umi_matrix_7551_cells.csv")

# The marker file

# marker_file_path <- system.file("extdata", "pbmc_bad_markers.txt",
#                                 package = "garnett")

marker_file_path_ABC <- "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/MarkerGene_Blood_cells.txt"
marker_file_path_CM2 <- "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/MarkerGene_Blood_cells_CellMarker2_filtered.txt"
marker_file_path_CM3 <- "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/MarkerGene_Blood_cells_CellMarker2_BM3.txt"
marker_file_path_CM4 <- "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/cell_types/MarkerGene_Blood_cells_CellMarker2_BM4.txt"
marker_file_path_CM5 <- '/home/ming/Desktop/scHBB/cellmarkers/MarkerGene_Blood_cells_CellMarker2_BM5.txt'
# For the BM_cds, check merge_BM.R
BM_cds <- readRDS(file = '/home/ming/Desktop/scHBB/cellmarkers/BM_cds.rds')


#! NOT USE THE BLOOD_GARNETT
#marker_check <- check_markers(Blood_garnett, marker_file = marker_file_path_CM2,
#                              db=org.Hs.eg.db,
#                              cds_gene_id_type = "ENSEMBL",
#                              marker_file_gene_id_type = "SYMBOL")
#marker_check_02 <- marker_check[marker_check$marker_score > 0.2 & marker_check$ambiguity < 0.5,]
#marker_check_02 <- marker_check_02 %>% drop_na(cell_type)

#plot_markers(marker_check_02)
#plot_markers(marker_check_02[marker_check_02$cell_type != "BasoE/ProE",])


#marker_check <- check_markers(Blood_garnett, marker_file = marker_file_path_CM2,
#                              db=org.Hs.eg.db,
#                              cds_gene_id_type = "ENSEMBL",
#                              marker_file_gene_id_type = "SYMBOL")
#marker_check_02 <- marker_check[marker_check$marker_score > 0.2 & marker_check$ambiguity < 0.5,]
#marker_check_02 <- marker_check_02 %>% drop_na(cell_type)

#plot_markers(marker_check_02)

## Dataset 3 PH 2020 ##
BM_cds <- estimateSizeFactors(BM_cds)
# CM2
marker_check_BM <- check_markers(BM_cds, marker_file = marker_file_path_CM2,
                                 db=org.Hs.eg.db,
                                 cds_gene_id_type = "SYMBOL",
                                 marker_file_gene_id_type = "SYMBOL")
plot_markers(marker_check_BM)
marker_check_BM_02 <- marker_check_BM[marker_check_BM$marker_score > 0.2 & marker_check_BM$ambiguity < 0.5,]
marker_check_BM_02 <- marker_check_BM_02 %>% drop_na(cell_type)
plot_markers(marker_check_BM_02)

# CM5
marker_check_BM5 <- check_markers(BM_cds, marker_file = marker_file_path_CM5,
                                  db=org.Hs.eg.db,
                                  cds_gene_id_type = "SYMBOL",
                                  marker_file_gene_id_type = "SYMBOL")
plot_markers(marker_check_BM5)
marker_check_BM5_02 <- marker_check_BM5[marker_check_BM5$marker_score > 0.2 & marker_check_BM5$ambiguity < 0.5,]
marker_check_BM5_02 <- marker_check_BM5_02 %>% drop_na(cell_type)
plot_markers(marker_check_BM5_02)

## Train the classifier
# BM2
Blood_classifier <- train_cell_classifier(Blood_garnett, marker_file = marker_file_path_CM2,
                                          db=org.Hs.eg.db,
                                          cds_gene_id_type = "ENSEMBL",
                                          num_unknown = 50,
                                          marker_file_gene_id_type = "SYMBOL")


# marker file CM2
Blood_classifier_BM <- train_cell_classifier(BM_cds, marker_file = marker_file_path_CM2,
                                             db=org.Hs.eg.db,
                                             cds_gene_id_type = "SYMBOL",
                                             num_unknown = 50,
                                             marker_file_gene_id_type = "SYMBOL")

# marker file CM5
Blood_classifier_BM5 <- train_cell_classifier(BM_cds, marker_file = marker_file_path_CM5,
                                              db=org.Hs.eg.db,
                                              cds_gene_id_type = "SYMBOL",
                                              num_unknown = 10,
                                              eRDS(data_T3,file = '/home/ming/Desktop/scHBB/data_T3_int_seurat.rds')
                                              saveRDS(data_UT,file = '/home/ming/Desktop/scHBB/data_UT_int_seurat.rds')
                                              saveRDS(data_RNP,file = '/home/ming/Desktop/scHBB/data_RNP_int_seurat.rds')             marker_file_gene_id_type = "SYMBOL")
saveRDS(Blood_classifier_BM5,file = '/home/ming/Desktop/scHBB/cellmarkers/Model_BM5.rds' )

## View the classification genes

Blood_feature_genes <- get_feature_genes(Blood_classifier_BM,
                                         node = "root",
                                         db = org.Hs.eg.db)
