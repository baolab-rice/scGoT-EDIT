library(DESeq2)
library(Matrix)
library(purrr)
library(S4Vectors)
library(tibble)
library(pheatmap)
library(apeglm)
library(png)
library(RColorBrewer)
library(EnhancedVolcano)

'/home/ming/Desktop/scHBB/tables/'

############################## GENOTYPES #################################

data_RNP_int_harmony <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_RNP_int_harmony.rds')
data_T1_int_harmony <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T1_int_harmony.rds')
data_T3_int_harmony <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T3_int_harmony.rds')
data_UT_int_harmony <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_UT_int_harmony.rds')

data_RNP_int_seurat <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_RNP_int_seurat.rds')
data_T1_int_seurat <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T1_int_seurat.rds')
data_T3_int_seurat <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T3_int_seurat_alt.rds')
data_UT_int_seurat <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_UT_int_seurat.rds')

data_T3_int_seurat_new <- readRDS(file = '/home/ming/Desktop/scHBB/saved_sessions/int/data_T3_int_seurat_disp.rds')

## Prepare the cell barcodes
#write.csv(data_RNP_T3s@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/20230512_scHBB_RNP_T3_BCs.csv")
#write.csv(data_RD_T3s@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/20230512_scHBB_RD_T3_BCs.csv")
#write.csv(data_UT_T3s@meta.data,"/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/7_samples_transcriptome/20230512_scHBB_UT_T3_BCs.csv")

HBB_allele_T3 <- read_csv('/home/ming/Desktop/scHBB/tables/20230621_T3_Genotypes_10_deletions.csv')
HBB_allele_T1 <- read_csv('/home/ming/Desktop/scHBB/tables/20230710_T1_Genotypes.csv')

FeaturePlot(data_T3_int_seurat,
            features = c("HBB","HBD","HBG1","HBG2","HBE1","HBA1","HBA2","GYPA","MALAT1"),
            cols = c("grey","#f58231"),
            keep.scale = "all")

DimPlot(data_T3_int_seurat, reduction = "umap", label = TRUE, repel = TRUE,pt.size = 1, label.color = "black", label.size = 10, group.by = "RNA_snn_res.0.5")


# Re-order the clusters
#my_levels <- c(11,9,1,5,3,0,10,7,2,12,6,4,8)
#Idents(object = data_T3_int_seurat) <- factor(Idents(data_T3_int_seurat), levels= my_levels)

VlnPlot(data_T3_int_seurat,
        features = c("HBB","HBD","HBG1","HBG2","HBE1","HBA1","HBA2","GYPA","MALAT1"))

##### Mapping genotyping to transcriptome (tables are pre-merged)
data_T3_int_seurat <- AddMetaData(object = data_T3_int_seurat,
                       metadata = HBB_allele_T3$Genotype_group,
                       col.name = "Genotype_group")
data_T3_int_seurat <- AddMetaData(object = data_T3_int_seurat,
                                  metadata = HBB_allele_T3$Deletions,
                                  col.name = "Deletions")


data_T1_int_seurat <- AddMetaData(object = data_T1_int_seurat,
                                  metadata = HBB_allele_T1$Genotype_group,
                                  col.name = "Genotype_group")


# Change the cell annotation
data_T3_int_seurat <- RenameIdents(object = data_T3_int_seurat, `5` = "ProE/BasoE")
data_T3_int_seurat <- RenameIdents(object = data_T3_int_seurat, `3` = "ProE/BasoE")
data_T3_int_seurat <- RenameIdents(object = data_T3_int_seurat, `0` = "PolyE")
data_T3_int_seurat <- RenameIdents(object = data_T3_int_seurat, `10` = "PolyE")
data_T3_int_seurat <- RenameIdents(object = data_T3_int_seurat, `2` = "Early-OrthE")
data_T3_int_seurat <- RenameIdents(object = data_T3_int_seurat, `4` = "Early-OrthE")
data_T3_int_seurat <- RenameIdents(object = data_T3_int_seurat, `7` = "Early-OrthE")
data_T3_int_seurat <- RenameIdents(object = data_T3_int_seurat, `8` = "Late-OrthE")


my_levels <- c("9","1","ProE/BasoE","PolyE","Early-OrthE","12","Late-OrthE","11","6")
Idents(object = data_T3_int_seurat) <- factor(Idents(data_T3_int_seurat), levels= my_levels)
data_T3_int_seurat@meta.data$celltype <- Idents(object = data_T3_int_seurat)
VlnPlot(data_T3_int_seurat,
            features = c("HBB","HBD","HBG1","HBG2","HBE1","HBA1","HBA2","GYPA","MALAT1"),
            assay = "RNA",
            idents =  c("12","1","9","ProE/BasoE","PolyE","Early-OrthE","Late-OrthE"))


data_T3_int_seurat_filtered <- subset(data_T3_int_seurat, subset = (celltype == "12" | celltype == "ProE/BasoE" | celltype == "PolyE" | celltype == "Early-OrthE" | celltype == "Late-OrthE"))


DimPlot(data_T3_int_seurat,
        reduction = "umap",
        group.by = 'Genotype_group',
        split.by = "orig.ident",
        cols = c('#e6beff', '#808080', '#bcf60c', '#911eb4', '#808000', '#008080', '#000075', '#f032e6', '#ffd8b1', '#4363d8', '#46f0f0', '#f58231', '#aaffc3', '#ffe119','#3cb44b','#e6194b','#fabebe','#9a6324', '#3d8000', '#4f0000', '#231000', '#ac3000', '#f19000','#34b000','#e4b000','#fbe000','#9a6364'),
        pt.size = 1)

DimPlot(data_T3_int_seurat,
        reduction = "umap",
        group.by = 'Genotype_group',
        cols = c('white', 'white', 'white', 'white', 'white', 'white', 'white', 'white', 'white', 'white', 'white', '#f58231', 'white', '#3cb44b','#4363d8','#e6194b','white','white', 'white', 'white', '#231000', 'red', 'white','white','#bcf60c','#fbe000','#fabebe'),
        pt.size = 1)
#         order = c("LI/SI_Out","LD/SCD","HBD/LD","HBD/SCD","HBD/SI_In","SCD/SI_In","homo_HBD","homo_SCD","HBD/SI_Out","SI_In/SI_In","homo_SI_In","SI_In/SI_Out","LD/SI_In","SCD/SI_Out","homo_LD","homo_SI_Out","SI_Out/SI_Out","LD/SI_Out"),

#      cols = c('#e6194b', '#3cb44b', '#ffe119', '#4363d8', '#f58231', '#911eb4', '#46f0f0', '#f032e6', '#bcf60c', '#fabebe', '#008080', '#e6beff', '#9a6324', '#fffac8', '#800000', '#aaffc3', '#808000', '#ffd8b1', '#000075', '#808080', '#999999'),
DimPlot(data_T3_int_seurat,
        reduction = "umap",
        group.by = 'Genotype_group',
        cols = c('#bcf60c', '#f58231', '#bcf60c', '#ffd8b1', '#4363d8', '#f58231', '#bcf60c', '#ffd8b1', '#4363d8', '#bcf60c', '#bcf60c', '#f58231', '#bcf60c', '#ffd8b1','#4363d8','#f58231','#f58231','#f58231', '#f58231', 'red', 'lightgrey', '#ffd8b1', '#4363d8','#ffd8b1','#4363d8','#4363d8'),
        pt.size = 1)

DimPlot(data_T3_int_seurat_filtered,
        reduction = "umap",
        group.by = 'Deletions',
        Idents("Genotype:-1","Genotype:-1/-12","Genotype:-1/-3","Genotype:-3","Genotype:-8","Genotype:-8/-1","Genotype:-8/-3"),
        cols = c('#e6beff', '#808080', '#bcf60c', '#911eb4', '#808000', '#008080', '#000075','white'),
        pt.size = 1)

################## DEG ANALYSIS ######################
# alpha: HBA1, HBA2,HBM, beta: HBB, HBD, HBE1  (early embryo), HBG1, HBG2, HBQ1 (early embryo), zeta: HBZ (early embryo)
data_T3_int_seurat_RNP <- subset(data_T3_int_seurat_filtered, orig.ident == "scHBB_RNP_T3")
data_T3_int_seurat_UT <- subset(data_T3_int_seurat_filtered, orig.ident == "scHBB_UT_T3")
data_T3_int_seurat_RD <- subset(data_T3_int_seurat_filtered, orig.ident == "scHBB_RD_T3")
avg_HBB_genotype_RNP <- AverageExpression(
  data_T3_int_seurat_RNP,
  assays = "RNA",
  features = c("HBB","HBD","HBG1","HBG2","HBM","HBA1","HBA2"),
  return.seurat = FALSE,
  group.by = "Genotype_group",
  add.ident = NULL,
  slot = "data",
  verbose = TRUE)
avg_HBB_genotype_RD <- AverageExpression(
  data_T3_int_seurat_RD,
  assays = "RNA",
  features = c("HBB","HBD","HBG1","HBG2","HBM","HBA1","HBA2"),
  return.seurat = FALSE,
  group.by = "Genotype_group",
  add.ident = NULL,
  slot = "data",
  verbose = TRUE)
avg_HBB_genotype_UT <- AverageExpression(
  data_T3_int_seurat_UT,
  assays = "RNA",
  features = c("HBB","HBD","HBG1","HBG2","HBM","HBA1","HBA2"),
  return.seurat = TRUE,
  group.by = "Genotype_group",
  add.ident = NULL,
  slot = "data",
  verbose = TRUE)

write.table(avg_HBB_genotype_RNP, sep = ",", file = '/home/ming/Desktop/scHBB/tables/20230717_avg_HBB_related_genes_by_genotype_RNP.csv')
write.table(avg_HBB_genotype_RD, sep = ",", file = '/home/ming/Desktop/scHBB/tables/20230717_avg_HBB_related_genes_by_genotype_RD.csv')
write.table(avg_HBB_genotype_UT, sep = ",", file = '/home/ming/Desktop/scHBB/tables/20230717_avg_HBB_related_genes_by_genotype_UT.csv')

# raw counts
GENES<-rownames(data_T3_int_seurat_filtered@assays$RNA)
CELLs<-colnames(data_T3_int_seurat_filtered@assays$RNA)
indMyGene<-which(GENES=="HBB" | GENES=="HBD" | GENES=="HBG1" | GENES=="HBG2" | GENES=="HBM" | GENES=="HBA1" | GENES=="HBA2")
CountMyGeneMyCell<-GetAssayData(object = data_T3_int_seurat_filtered@assays$RNA, slot = 'counts')[indMyGene, CELLs]

write.table(CountMyGeneMyCell, sep = ",", file = '/home/ming/Desktop/scHBB/tables/20230718_raw_HBB_related_genes_expression.csv')


ggplot(data=avg_HBB_genotype$RNA) +
  geom_bar(stat="identity", fill="steelblue")


# Cell annotation to cell types instead of clutser number
#data_T3_int_seurat <- RenameIdents(object = data_T3_int_seurat, `5` = "ori_9")

# Conver Seurat object to singlecellexperiment object
counts <- data_T3_int_seurat@assays$RNA@counts
metdata <- data_T3_int_seurat@meta.data
metadata$cluster_id <- factor()

## Define the DE groups to be compared

# Define each group to find markers
data.markers_T3_seurat <- FindAllMarkers(data_T3_int_seurat, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)


## Base cell types
data_T3_base <- subset(data_T3_int_seurat, idents = c("ProE/BasoE","PolyE","Early-OrthE","Late-OrthE"))
data_T3_ProE_Baso <- subset(x = data_T3_base, idents = "ProE/BasoE")
data_T3_PolyE <- subset(x = data_T3_base, idents = "PolyE")
data_T3_early_OrthoE <- subset(x = data_T3_base, idents = "Early-OrthE")
data_T3_late_OrthoE <- subset(x = data_T3_base, idents = "Late-OrthE")

## cluster 12 related
data_T3_c12 <- subset(data_T3_int_seurat, idents = '12')

data_T3_RD_c12_HDR_SIOUT <- subset(x = data_T3_c12, subset = (Genotype_group == "HDR/SI_Out") & (orig.ident == "scHBB_RD_T3"))
data_T3_RD_c12_homo_SIOUT <- subset(x = data_T3_c12, subset = (Genotype_group == "homo_SI_Out") & (orig.ident == "scHBB_RD_T3"))
data_T3_RD_c12_SIOUT_SIOUT <- subset(x = data_T3_c12, subset = (Genotype_group == "SI_Out/SI_Out") & (orig.ident == "scHBB_RD_T3"))

data_T3_RNP_c12_homo_SIOUT <- subset(x = data_T3_c12, subset = (Genotype_group == "homo_SI_Out") & (orig.ident == "scHBB_RNP_T3"))
data_T3_RNP_c12_SIOUT_SIOUT <- subset(x = data_T3_c12, subset = (Genotype_group == "SI_Out/SI_Out") & (orig.ident == "scHBB_RNP_T3"))

## non cluster 12 related -> Early-OrthoE
#data_T3_n12 <- subset(data_T3_int_seurat, idents = c("ProE/BasoE","PolyE","Early-OrthE","Late-OrthE"))

data_T3_EOE_HDR_SIOUT <- subset(x = data_T3_early_OrthoE, subset = (Genotype_group == "HDR/SI_Out") )
data_T3_EOE_homo_SIOUT <- subset(x = data_T3_early_OrthoE, subset = (Genotype_group == "homo_SI_Out") )
data_T3_EOE_SIOUT_SIOUT <- subset(x = data_T3_early_OrthoE, subset = (Genotype_group == "SI_Out/SI_Out") )

## general types
data_T3_gen <- subset(data_T3_int_seurat, idents = c("ProE/BasoE","PolyE","Early-OrthE","12","Late-OrthE"))

data_T3_gen_homo_HDR  <- subset(x = data_T3_gen, subset = Genotype_group == "homo_HDR")
data_T3_gen_homo_SCD <- subset(x = data_T3_gen, subset = Genotype_group == "homo_SCD")
data_T3_gen_multi <- subset(x = data_T3_gen, subset = Genotype_group == "multi")

#"homo_LD","HDR/LD","HBD/LD","LD/LD","LD/SCD","LD/SI_In","LD/SI_Out"
data_T3_gen_homo_LD <- subset(x = data_T3_gen, subset = Genotype_group == "homo_LD")
data_T3_gen_HDR_LD <- subset(x = data_T3_gen, subset = Genotype_group == "HDR/LD")
data_T3_gen_HBD_LD <- subset(x = data_T3_gen, subset = Genotype_group == "HBD/LD")
data_T3_gen_LD_LD <- subset(x = data_T3_gen, subset = Genotype_group == "LD/LD")
data_T3_gen_LD_SCD <- subset(x = data_T3_gen, subset = Genotype_group == "LD/SCD")
data_T3_gen_LD_SI_In <- subset(x = data_T3_gen, subset = Genotype_group == "LD/SI_In")
data_T3_gen_LD_SI_Out <- subset(x = data_T3_gen, subset = Genotype_group == "LD/SI_Out")
data_T3_gen_LD <-merge(data_T3_gen_homo_LD,
                       y = c(data_T3_gen_HDR_LD,data_T3_gen_HBD_LD,data_T3_gen_LD_LD,data_T3_gen_LD_SCD,data_T3_gen_LD_SI_In,data_T3_gen_LD_SI_Out),
                       add.cell.ids = c("homo_LD","HDR/LD","HBD/LD","LD/LD","LD/SCD","LD/SI_In","LD/SI_Out"),
                       project = "data_T3_gen_LD")

#"HBD/SI_In","HDR/SI_In","homo_SI_In","LD/SI_In","SCD/SI_In","SI_In/SI_In","SI_In/SI_Out"
data_T3_gen_HBD_SI_In <- subset(x = data_T3_gen, subset = Genotype_group == "HBD/SI_In")
data_T3_gen_HDR_SI_In <- subset(x = data_T3_gen, subset = Genotype_group == "HDR/SI_In")
data_T3_gen_homo_SI_In <- subset(x = data_T3_gen, subset = Genotype_group == "homo_SI_In")
data_T3_gen_SCD_SI_In <- subset(x = data_T3_gen, subset = Genotype_group == "SCD/SI_In")
data_T3_gen_SI_In_SI_In <- subset(x = data_T3_gen, subset = Genotype_group == "SI_In/SI_In")
data_T3_gen_SI_In_SI_Out <- subset(x = data_T3_gen, subset = Genotype_group == "SI_In/SI_Out")
data_T3_gen_SI_In <-merge(data_T3_gen_HBD_SI_In,
                          y = c(data_T3_gen_HDR_SI_In,data_T3_gen_homo_SI_In,data_T3_gen_LD_SI_In,data_T3_gen_SCD_SI_In,data_T3_gen_SI_In_SI_In,data_T3_gen_SI_In_SI_Out),
                          add.cell.ids = c("HBD/SI_In","HDR/SI_In","homo_SI_In","LD/SI_In","SCD/SI_In","SI_In/SI_In","SI_In/SI_Out"),
                          project = "data_T3_gen_SI_In")

#"HBD/SI_Out","HDR/SI_Out","homo_SI_Out","LD/SI_Out","SCD/SI_Out","SI_In/SI_Out","SI_Out/SI_Out"
data_T3_gen_HBD_SI_Out <- subset(x = data_T3_gen, subset = Genotype_group == "HBD/SI_Out")
data_T3_gen_HDR_SI_Out <- subset(x = data_T3_gen, subset = Genotype_group == "HDR/SI_Out")
data_T3_gen_homo_SI_Out <- subset(x = data_T3_gen, subset = Genotype_group == "homo_SI_Out")
data_T3_gen_SCD_SI_Out <- subset(x = data_T3_gen, subset = Genotype_group == "SCD/SI_Out")
data_T3_gen_SI_In_SI_Out <- subset(x = data_T3_gen, subset = Genotype_group == "SI_In/SI_Out")
data_T3_gen_SI_Out_SI_Out <- subset(x = data_T3_gen, subset = Genotype_group == "SI_Out/SI_Out")
data_T3_gen_SI_Out <-merge(data_T3_gen_HBD_SI_Out,
                           y = c(data_T3_gen_HDR_SI_Out,data_T3_gen_homo_SI_Out,data_T3_gen_LD_SI_Out,data_T3_gen_SCD_SI_Out,data_T3_gen_SI_In_SI_Out,data_T3_gen_SI_Out_SI_Out),
                           add.cell.ids = c("HBD/SI_Out","HDR/SI_Out","homo_SI_Out","LD/SI_Out","SCD/SI_Out","SI_In/SI_Out","SI_Out/SI_Out"),
                           project = "data_T3_gen_SI_Out")


## Find the DEG between each pair of groups
## Cell type comparison
# ProE/BasoE vs PolyE
marker.data_T3_base_PBEvsPoE<- FindMarkers(data_T3_base,
                                           assay = "RNA",
                                           ident.2 = "ProE/BasoE",
                                           ident.1 = "PolyE",
                                           logfc.threshold = 0.25,
                                           test.use = "MAST")
EnhancedVolcano(marker.data_T3_base_PBEvsPoE, x = "avg_log2FC", y = "p_val_adj", lab = rownames(marker.data_T3_base_PBEvsPoE))

# PolyE vs Early-OrthoE
marker.data_T3_base_PoEvsEOE<- FindMarkers(data_T3_base,
                                           assay = "integrated",
                                           ident.2 = "PolyE",
                                           ident.1 = "Early-OrthE",
                                           logfc.threshold = 0.25,
                                           test.use = "MAST")
EnhancedVolcano(marker.data_T3_base_PoEvsEOE, x = "avg_log2FC", y = "p_val_adj", lab = rownames(marker.data_T3_base_PoEvsEOE))

marker.data_T3_base_PoEvsEOE<- FindMarkers(data_T3_base,
                                           assay = "RNA",
                                           ident.2 = "PolyE",
                                           ident.1 = "Early-OrthE",
                                           logfc.threshold = 0.25,
                                           test.use = "MAST")
EnhancedVolcano(marker.data_T3_base_PoEvsEOE, x = "avg_log2FC", y = "p_val_adj", lab = rownames(marker.data_T3_base_PoEvsEOE))


# Early-OrthoE vs Late-OrthoE
marker.data_T3_base_EOEvsLOE<- FindMarkers(data_T3_base,
                                           assay = "RNA",
                                           ident.2 = "Early-OrthE",
                                           ident.1 = "Late-OrthE",
                                           logfc.threshold = 0.25,
                                           test.use = "MAST")
EnhancedVolcano(marker.data_T3_base_EOEvsLOE, x = "avg_log2FC", y = "p_val_adj", lab = rownames(marker.data_T3_base_EOEvsLOE))

## RD vs UT
data_T3_ProE_Baso

data_T3_PolyE
data_T3_early_OrthoE
data_T3_late_OrthoE

# ProE/BasoE
marker.data_T3_PBE_RDvsUT <- FindMarkers(data_T3_base,
                                           assay = "RNA",
                                           ident.1 = "scHBB_RD_T3",
                                           ident.2 = "scHBB_UT_T3",
                                           group.by = 'orig.ident',
                                           logfc.threshold = 0.25,
                                           subset.ident = "ProE/BasoE",
                                           test.use = "MAST")
EnhancedVolcano(marker.data_T3_PBE_RDvsUT,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(marker.data_T3_PBE_RDvsUT),
                pCutoff = 1e-05,
                FCcutoff = 0.2)

marker.data_T3_PBE_RNPvsUT <- FindMarkers(data_T3_base,
                                         assay = "RNA",
                                         ident.1 = "scHBB_RNP_T3",
                                         ident.2 = "scHBB_UT_T3",
                                         group.by = 'orig.ident',
                                         logfc.threshold = 0.25,
                                         subset.ident = "ProE/BasoE",
                                         test.use = "MAST")
EnhancedVolcano(marker.data_T3_PBE_RNPvsUT,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(marker.data_T3_PBE_RNPvsUT),
                pCutoff = 1e-05,
                FCcutoff = 0.5)
# GO enrichment analysis
GO_T3_PBE_RNPvsUT <- clusterProfiler::enrichGO(rownames(marker.data_T3_PBE_RNPvsUT), # vector of up regulated genes
                                         "org.Hs.eg.db", # orgdb= package that contains gene label types correspondances
                                         keyType = "SYMBOL", # indicate that genes are labeled using symbols
                                         ont = "BP") # which of the GO categories to test, here the "Biological Processes") # exclude gene sets that contain less than 50 genes
Dotplot_T3_PBE_RNPvsUT <- dotplot(GO_T3_PBE_RNPvsUT, showCategory=15)
Emapplot_T3_PBE_RNPvsUT <- enrichplot::emapplot(enrichplot::pairwise_termsim(GO_T3_PBE_RNPvsUT),
                                       showCategory = 15, cex_label_category = 1)
GO_plot_T3_PBE_RNPvsUT <- Dotplot_T3_PBE_RNPvsUT + Emapplot_T3_PBE_RNPvsUT
# reset to 0.5
#Idents(object = data_T3_ProE_Baso) <- factor(data_T3_ProE_Baso@meta.data$Genotype_group,
#                            levels=c("homo_SCD","homo_HBD","homo_HDR","HBD/HDR","HDR/SCD",
#                                     "SI_In/SI_In","homo_SI_In","SCD/SI_In","HBD/SI_In","HDR/SI_In",
#                                     "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
#                                     "homo_LD","LD/SI_Out","LD/SI_In","LD/SCD","HDR/LD",
#                                     "multi","NULL/NULL"))

Idents(object = data_T3_ProE_Baso) <- factor(data_T3_ProE_Baso@meta.data$Genotype_group,
                                             levels=c("NULL/NULL","multi",
                                                      "homo_LD","LD/SI_Out","LD/SI_In","LD/SCD","HDR/LD",
                                                      "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
                                                      "SI_In/SI_In","homo_SI_In","SCD/SI_In","HBD/SI_In","HDR/SI_In",
                                                      "homo_SCD","HDR/SCD","homo_HBD","HBD/HDR","homo_HDR"))
# D:"DDIT4","TMSB4X","NIBAN1","ATF5","HBB","BMPR2","PSAT1", U:"HBG2","HSP90AA1","HSP90AB1"
DotPlot(data_T3_ProE_Baso,
        assay = "RNA",
        cols = c("white","#E34234"),
        idents = c("NULL/NULL","multi",
                   "homo_LD","LD/SI_Out","LD/SI_In",
                   "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
                   "SI_In/SI_In","homo_SI_In","SCD/SI_In","HDR/SI_In",
                   "homo_SCD","HDR/SCD","homo_HBD","HBD/HDR","homo_HDR"),
        features = c("DDIT4","TMSB4X","NIBAN1","ATF5","HBB","BMPR2","PSAT1","HBG2","HSP90AA1","HSP90AB1"))
DotPlot(data_T3_ProE_Baso,
        assay = "RNA",
        cols = c("white","darkblue"),
        idents = c("NULL/NULL","multi",
                   "homo_LD","LD/SI_Out","LD/SI_In",
                   "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
                   "SI_In/SI_In","homo_SI_In","SCD/SI_In","HDR/SI_In",
                   "homo_SCD","HDR/SCD","homo_HBD","HBD/HDR","homo_HDR"),
        features = c("DDIT4","TMSB4X","NIBAN1","ATF5","HBB","BMPR2","PSAT1","HBG2","HSP90AA1","HSP90AB1"))

data_T3_ProE_Baso <- RenameIdents(object = data_T3_ProE_Baso, "homo_LD" = "LD-grouped","LD/SI_Out" = "LD-grouped","LD/SI_In" = "LD-grouped","LD/SCD" = "LD-grouped","HDR/LD" = "LD-grouped")
data_T3_ProE_Baso <- RenameIdents(object = data_T3_ProE_Baso, "SI_In/SI_In" = "SI_In-grouped","homo_SI_In" = "SI_In-grouped","SCD/SI_In" = "SI_In-grouped","HBD/SI_In" = "SI_In-grouped","HDR/SI_In" = "SI_In-grouped")
data_T3_ProE_Baso <- RenameIdents(object = data_T3_ProE_Baso, "SI_Out/SI_Out" = "SI_Out-grouped","homo_SI_Out" = "SI_Out-grouped","SI_In/SI_Out" = "SI_Out-grouped","SCD/SI_Out" = "SI_Out-grouped","HBD/SI_Out" = "SI_Out-grouped","HDR/SI_Out" = "SI_Out-grouped")
data_T3_ProE_Baso <- RenameIdents(object = data_T3_ProE_Baso, "homo_SCD" = "HDR/HBD/SCD-only-grouped","HDR/SCD" = "HDR/HBD/SCD-only-grouped","homo_HBD" = "HDR/HBD/SCD-only-grouped","HBD/HDR" = "HDR/HBD/SCD-only-grouped","homo_HDR" = "HDR/HBD/SCD-only-grouped")
Idents(object = data_T3_ProE_Baso) <- factor(Idents(data_T3_ProE_Baso), levels= c("NULL/NULL","multi","LD-grouped","SI_Out-grouped","SI_In-grouped","HDR/HBD/SCD-only-grouped"))
DotPlot(data_T3_ProE_Baso,
        assay = "RNA",
        cols = c("white","#E34234"),
        features = c("DDIT4","TMSB4X","NIBAN1","ATF5","HBB","BMPR2","PSAT1","HBG2","HSP90AA1","HSP90AB1"))
DotPlot(data_T3_ProE_Baso,
        assay = "RNA",
        cols = c("white","darkblue"),
        features = c("DDIT4","TMSB4X","NIBAN1","ATF5","HBB","BMPR2","PSAT1","HBG2","HSP90AA1","HSP90AB1"))
# PolyE
marker.data_T3_PoE_RDvsUT <- FindMarkers(data_T3_base,
                                         assay = "RNA",
                                         ident.1 = "scHBB_RD_T3",
                                         ident.2 = "scHBB_UT_T3",
                                         group.by = 'orig.ident',
                                         logfc.threshold = 0.25,
                                         subset.ident = "PolyE",
                                         test.use = "MAST")
EnhancedVolcano(marker.data_T3_PoE_RDvsUT,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(marker.data_T3_PoE_RDvsUT),
                pCutoff = 1e-05,
                FCcutoff = 0.2)

marker.data_T3_PoE_RNPvsUT <- FindMarkers(data_T3_base,
                                          assay = "RNA",
                                          ident.1 = "scHBB_RNP_T3",
                                          ident.2 = "scHBB_UT_T3",
                                          group.by = 'orig.ident',
                                          logfc.threshold = 0.25,
                                          subset.ident = "PolyE",
                                          test.use = "MAST")
EnhancedVolcano(marker.data_T3_PoE_RNPvsUT,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(marker.data_T3_PoE_RNPvsUT),
                pCutoff = 1e-05,
                FCcutoff = 0.5)
# GO enrichment analysis
GO_T3_PoE_RNPvsUT <- clusterProfiler::enrichGO(rownames(marker.data_T3_PoE_RNPvsUT), # vector of up regulated genes
                                               "org.Hs.eg.db", # orgdb= package that contains gene label types correspondances
                                               keyType = "SYMBOL", # indicate that genes are labeled using symbols
                                               ont = "BP") # which of the GO categories to test, here the "Biological Processes") # exclude gene sets that contain less than 50 genes
Dotplot_T3_PoE_RNPvsUT <- dotplot(GO_T3_PoE_RNPvsUT, showCategory=15)
Emapplot_T3_PoE_RNPvsUT <- enrichplot::emapplot(enrichplot::pairwise_termsim(GO_T3_PoE_RNPvsUT),
                                                showCategory = 15, cex_label_category = 1)
GO_plot_T3_PoE_RNPvsUT <- Dotplot_T3_PoE_RNPvsUT + Emapplot_T3_PoE_RNPvsUT

Idents(object = data_T3_PolyE) <- factor(data_T3_PolyE@meta.data$Genotype_group,
                                             levels=c("NULL/NULL","multi",
                                                      "homo_LD","LD/LD","LD/SI_Out","LD/SI_In","LD/SCD","HDR/LD",
                                                      "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
                                                      "SI_In/SI_In","homo_SI_In","SCD/SI_In","HBD/SI_In","HDR/SI_In",
                                                      "homo_SCD","HBD/SCD","HDR/SCD","homo_HBD","HBD/HDR","homo_HDR"))
# D:"DDIT4","HBB","TMSB4X","NIBAN1" U:"HBG2","HSP90AA1","HSP90AB1","HIST1H4C","HSPH1","RGS6","RELN","HSPA8","HBM","UBB","GAB1","MTRNR2L8"
DotPlot(data_T3_PolyE,
        assay = "RNA",
        cols = c("white","#E34234"),
        idents = c("NULL/NULL","multi",
                   "homo_LD","LD/SI_Out","LD/SI_In",
                   "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
                   "SI_In/SI_In","homo_SI_In","SCD/SI_In","HBD/SI_In","HDR/SI_In",
                   "homo_SCD","HDR/SCD","homo_HBD","HBD/HDR","homo_HDR"),
        features = c("DDIT4","HBB","TMSB4X","NIBAN1","HBG2","HSP90AA1","HSP90AB1","HIST1H4C","HSPH1","RGS6","RELN","HSPA8","HBM","UBB","GAB1","MTRNR2L8"))
DotPlot(data_T3_PolyE,
        assay = "RNA",
        cols = c("white","darkblue"),
        idents = c("NULL/NULL","multi",
                   "homo_LD","LD/SI_Out","LD/SI_In",
                   "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
                   "SI_In/SI_In","homo_SI_In","SCD/SI_In","HBD/SI_In","HDR/SI_In",
                   "homo_SCD","HDR/SCD","homo_HBD","HBD/HDR","homo_HDR"),
        features = c("DDIT4","HBB","TMSB4X","NIBAN1","HBG2","HSP90AA1","HSP90AB1","HIST1H4C","HSPH1","RGS6","RELN","HSPA8","HBM","UBB","GAB1","MTRNR2L8"))
data_T3_PolyE <- RenameIdents(object = data_T3_PolyE,
                              "homo_LD" = "LD-grouped",
                              "LD/SI_Out" = "LD-grouped",
                              "LD/SI_In" = "LD-grouped",
                              "LD/LD" = "LD-grouped",
                              "LD/SCD" = "LD-grouped",
                              "HDR/LD" = "LD-grouped")
data_T3_PolyE <- RenameIdents(object = data_T3_PolyE,
                              "SI_In/SI_In" =
                                "SI_In-grouped",
                              "homo_SI_In" = "SI_In-grouped",
                              "SCD/SI_In" = "SI_In-grouped",
                              "HBD/SI_In" = "SI_In-grouped",
                              "HDR/SI_In" = "SI_In-grouped")
data_T3_PolyE <- RenameIdents(object = data_T3_PolyE,
                              "SI_Out/SI_Out" = "SI_Out-grouped",
                              "homo_SI_Out" = "SI_Out-grouped",
                              "SI_In/SI_Out" = "SI_Out-grouped",
                              "SCD/SI_Out" = "SI_Out-grouped",
                              "HBD/SI_Out" = "SI_Out-grouped",
                              "HDR/SI_Out" = "SI_Out-grouped")
data_T3_PolyE <- RenameIdents(object = data_T3_PolyE,
                              "homo_SCD" = "HDR/HBD/SCD-only-grouped",
                              "HDR/SCD" = "HDR/HBD/SCD-only-grouped",
                              "homo_HBD" = "HDR/HBD/SCD-only-grouped",
                              "HBD/HDR" = "HDR/HBD/SCD-only-grouped",
                              "homo_HDR" = "HDR/HBD/SCD-only-grouped",
                              "HBD/SCD" = "HDR/HBD/SCD-only-grouped")
Idents(object = data_T3_PolyE) <- factor(Idents(data_T3_PolyE), levels= c("NULL/NULL","multi","LD-grouped","SI_Out-grouped","SI_In-grouped","HDR/HBD/SCD-only-grouped"))
DotPlot(data_T3_PolyE,
        assay = "RNA",
        cols = c("white","#E34234"),
        features = c("DDIT4","HBB","TMSB4X","NIBAN1","HBG2","HSP90AA1","HSP90AB1","HIST1H4C","HSPH1","RGS6","RELN","HSPA8","HBM","UBB","GAB1","MTRNR2L8"))
DotPlot(data_T3_PolyE,
        assay = "RNA",
        cols = c("white","darkblue"),
        features = c("DDIT4","HBB","TMSB4X","NIBAN1","HBG2","HSP90AA1","HSP90AB1","HIST1H4C","HSPH1","RGS6","RELN","HSPA8","HBM","UBB","GAB1","MTRNR2L8"))

# Early-OrthoE
marker.data_T3_EOE_RDvsUT <- FindMarkers(data_T3_base,
                                         assay = "RNA",
                                         ident.1 = "scHBB_RD_T3",
                                         ident.2 = "scHBB_UT_T3",
                                         group.by = 'orig.ident',
                                         logfc.threshold = 0.25,
                                         subset.ident = "Early-OrthE",
                                         test.use = "MAST")
EnhancedVolcano(marker.data_T3_EOE_RDvsUT,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(marker.data_T3_EOE_RDvsUT),
                pCutoff = 1e-05,
                FCcutoff = 0.2)
data_T3_base <- ScaleData(data_T3_base, assay = "RNA")
marker.data_T3_EOE_RNPvsUT <- FindMarkers(data_T3_base,
                                          assay = "RNA",
                                          ident.1 = "scHBB_RNP_T3",
                                          ident.2 = "scHBB_UT_T3",
                                          group.by = 'orig.ident',
                                          logfc.threshold = 0.25,
                                          subset.ident = "Early-OrthE",
                                          test.use = "MAST")
EnhancedVolcano(marker.data_T3_EOE_RNPvsUT,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(marker.data_T3_EOE_RNPvsUT),
                pCutoff = 1e-05,
                FCcutoff = 0.5)

Idents(object = data_T3_early_OrthoE) <- factor(data_T3_early_OrthoE@meta.data$Genotype_group,
                                         levels=c("NULL/NULL","multi",
                                                  "homo_LD","LD/LD","LD/SI_Out","LD/SI_In","LD/SCD","HBD/LD","HDR/LD",
                                                  "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
                                                  "SI_In/SI_In","homo_SI_In","SCD/SI_In","HBD/SI_In","HDR/SI_In",
                                                  "homo_SCD","HBD/SCD","HDR/SCD","homo_HBD","HBD/HDR","homo_HDR"))
# D:"HBB","ISG20","SH3BGRL3","NFIA","TMSB4X","LGALS3" D: "HBG2","HBG1","HSP90AA1","FOXP1","GDF15","HSP90AB1","SOD1","RGS6","YES1","OSBPL6","FRYL","UBC","CA1"
DotPlot(data_T3_early_OrthoE,
        assay = "RNA",
        cols = c("white","#E34234"),
        idents = c("NULL/NULL","multi",
                   "homo_LD","LD/SI_Out","LD/SI_In","HDR/LD",
                   "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
                   "SI_In/SI_In","homo_SI_In","SCD/SI_In","HDR/SI_In",
                   "homo_SCD","HDR/SCD","homo_HBD","HBD/HDR","homo_HDR"),
        features = c("HBB","ISG20","SH3BGRL3","NFIA","TMSB4X","LGALS3","HBG2","HBG1","HSP90AA1","FOXP1","GDF15","HSP90AB1","SOD1","RGS6","YES1","OSBPL6","FRYL","UBC","CA1"))
DotPlot(data_T3_early_OrthoE,
        assay = "RNA",
        cols = c("white","darkblue"),
        idents = c("NULL/NULL","multi",
                   "homo_LD","LD/SI_Out","LD/SI_In","HDR/LD",
                   "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
                   "SI_In/SI_In","homo_SI_In","SCD/SI_In","HDR/SI_In",
                   "homo_SCD","HDR/SCD","homo_HBD","HBD/HDR","homo_HDR"),
        features = c("HBB","ISG20","SH3BGRL3","NFIA","TMSB4X","LGALS3","HBG2","HBG1","HSP90AA1","FOXP1","GDF15","HSP90AB1","SOD1","RGS6","YES1","OSBPL6","FRYL","UBC","CA1"))
data_T3_early_OrthoE <- RenameIdents(object = data_T3_early_OrthoE,
                              "homo_LD" = "LD-grouped",
                              "LD/SI_Out" = "LD-grouped",
                              "LD/SI_In" = "LD-grouped",
                              "LD/LD" = "LD-grouped",
                              "LD/SCD" = "LD-grouped",
                              "HBD/LD" = "LD-grouped",
                              "HDR/LD" = "LD-grouped")
data_T3_early_OrthoE <- RenameIdents(object = data_T3_early_OrthoE,
                              "SI_In/SI_In" ="SI_In-grouped",
                              "homo_SI_In" = "SI_In-grouped",
                              "SCD/SI_In" = "SI_In-grouped",
                              "HBD/SI_In" = "SI_In-grouped",
                              "HDR/SI_In" = "SI_In-grouped")
data_T3_early_OrthoE <- RenameIdents(object = data_T3_early_OrthoE,
                              "SI_Out/SI_Out" = "SI_Out-grouped",
                              "homo_SI_Out" = "SI_Out-grouped",
                              "SI_In/SI_Out" = "SI_Out-grouped",
                              "SCD/SI_Out" = "SI_Out-grouped",
                              "HBD/SI_Out" = "SI_Out-grouped",
                              "HDR/SI_Out" = "SI_Out-grouped")
data_T3_early_OrthoE <- RenameIdents(object = data_T3_early_OrthoE,
                              "homo_SCD" = "HDR/HBD/SCD-only-grouped",
                              "HDR/SCD" = "HDR/HBD/SCD-only-grouped",
                              "homo_HBD" = "HDR/HBD/SCD-only-grouped",
                              "HBD/HDR" = "HDR/HBD/SCD-only-grouped",
                              "homo_HDR" = "HDR/HBD/SCD-only-grouped",
                              "HBD/SCD" = "HDR/HBD/SCD-only-grouped")
Idents(object = data_T3_early_OrthoE) <- factor(Idents(data_T3_early_OrthoE), levels= c("NULL/NULL","multi","LD-grouped","SI_Out-grouped","SI_In-grouped","HDR/HBD/SCD-only-grouped"))
DotPlot(data_T3_early_OrthoE,
        assay = "RNA",
        cols = c("white","#E34234"),
        features = c("HBB","ISG20","SH3BGRL3","NFIA","TMSB4X","LGALS3","HBG2","HBG1","HSP90AA1","FOXP1","GDF15","HSP90AB1","SOD1","RGS6","YES1","OSBPL6","FRYL","UBC","CA1"))
DotPlot(data_T3_early_OrthoE,
        assay = "RNA",
        cols = c("white","darkblue"),
        features = c("HBB","ISG20","SH3BGRL3","NFIA","TMSB4X","LGALS3","HBG2","HBG1","HSP90AA1","FOXP1","GDF15","HSP90AB1","SOD1","RGS6","YES1","OSBPL6","FRYL","UBC","CA1"))


# Late-OrthoE
marker.data_T3_LOE_RDvsUT <- FindMarkers(data_T3_base,
                                         assay = "RNA",
                                         ident.1 = "scHBB_RD_T3",
                                         ident.2 = "scHBB_UT_T3",
                                         group.by = 'orig.ident',
                                         logfc.threshold = 0.25,
                                         subset.ident = "Late-OrthE",
                                         test.use = "MAST")
EnhancedVolcano(marker.data_T3_LOE_RDvsUT,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(marker.data_T3_LOE_RDvsUT),
                pCutoff = 1e-05,
                FCcutoff = 0.2)

marker.data_T3_LOE_RNPvsUT <- FindMarkers(data_T3_base,
                                          assay = "RNA",
                                          ident.1 = "scHBB_RNP_T3",
                                          ident.2 = "scHBB_UT_T3",
                                          group.by = 'orig.ident',
                                          logfc.threshold = 0.25,
                                          subset.ident = "Late-OrthE",
                                          test.use = "MAST")
EnhancedVolcano(marker.data_T3_LOE_RNPvsUT,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(marker.data_T3_LOE_RNPvsUT),
                pCutoff = 1e-03,
                FCcutoff = 0.5)

Idents(object = data_T3_late_OrthoE) <- factor(data_T3_late_OrthoE@meta.data$Genotype_group,
                                                levels=c("NULL/NULL","multi",
                                                         "LD/SI_In","HDR/LD",
                                                         "SI_Out/SI_Out","homo_SI_Out","SI_In/SI_Out","SCD/SI_Out","HBD/SI_Out","HDR/SI_Out",
                                                         "SI_In/SI_In","homo_SI_In","SCD/SI_In","HBD/SI_In","HDR/SI_In",
                                                         "homo_SCD","HBD/SCD","HDR/SCD","HBD/HDR","homo_HBD","homo_HDR"))
# U: "HBG2","HBG1","HSP90AA1","HSP90AB1","SOD1","UBB","RPS28","RPL23A","PRL34","PRL15","RPL13A","MTRNR2L8","UBL5","EPB41"
DotPlot(data_T3_late_OrthoE,
        assay = "RNA",
        cols = c("white","#E34234"),
        idents = c("NULL/NULL",
                   "homo_SI_Out","SI_In/SI_Out","HDR/SI_Out",
                   "SI_In/SI_In","HDR/SI_In","homo_SI_In",
                   "homo_HBD","homo_HDR","homo_SCD"),
        features = c("HBG2","HBG1","HSP90AA1","HSP90AB1","SOD1","UBB","RPS28","RPL23A","PRL34","PRL15","RPL13A","MTRNR2L8","UBL5","EPB41"))
data_T3_late_OrthoE <- RenameIdents(object = data_T3_late_OrthoE,
                                     "LD/SI_In" = "LD-grouped",
                                     "HDR/LD" = "LD-grouped")
data_T3_late_OrthoE <- RenameIdents(object = data_T3_late_OrthoE,
                                     "SI_In/SI_In" ="SI_In-grouped",
                                     "homo_SI_In" = "SI_In-grouped",
                                     "SCD/SI_In" = "SI_In-grouped",
                                     "HBD/SI_In" = "SI_In-grouped",
                                     "HDR/SI_In" = "SI_In-grouped")
data_T3_late_OrthoE <- RenameIdents(object = data_T3_late_OrthoE,
                                     "SI_Out/SI_Out" = "SI_Out-grouped",
                                     "homo_SI_Out" = "SI_Out-grouped",
                                     "SI_In/SI_Out" = "SI_Out-grouped",
                                     "SCD/SI_Out" = "SI_Out-grouped",
                                     "HBD/SI_Out" = "SI_Out-grouped",
                                     "HDR/SI_Out" = "SI_Out-grouped")
data_T3_late_OrthoE <- RenameIdents(object = data_T3_late_OrthoE,
                                     "homo_SCD" = "HDR/HBD/SCD-only-grouped",
                                     "HDR/SCD" = "HDR/HBD/SCD-only-grouped",
                                     "homo_HBD" = "HDR/HBD/SCD-only-grouped",
                                     "HBD/HDR" = "HDR/HBD/SCD-only-grouped",
                                     "homo_HDR" = "HDR/HBD/SCD-only-grouped",
                                     "HBD/SCD" = "HDR/HBD/SCD-only-grouped")
Idents(object = data_T3_late_OrthoE) <- factor(Idents(data_T3_late_OrthoE), levels= c("NULL/NULL","multi","LD-grouped","SI_Out-grouped","SI_In-grouped","HDR/HBD/SCD-only-grouped"))
DotPlot(data_T3_late_OrthoE,
        assay = "RNA",
        cols = c("white","#E34234"),
        features = c("HBG2","HBG1","HSP90AA1","HSP90AB1","SOD1","UBB","RPS28","RPL23A","PRL34","PRL15","RPL13A","MTRNR2L8","UBL5","EPB41"))



### c12 vs EOE
## HDR_SIOUT
# RD
data_T3_RD_c12_HDR_SIOUT@meta.data$new_group <- "c12"
data_T3_EOE_HDR_SIOUT@meta.data$new_group <- "nc12"
data_T3_DEG_c12_HDR_SIOUT <- merge(data_T3_RD_c12_HDR_SIOUT, data_T3_EOE_HDR_SIOUT)
Idents(data_T3_DEG_c12_HDR_SIOUT) <- "new_group"
data_T3_DEG_c12_HDR_SIOUT <- ScaleData(data_T3_DEG_c12_HDR_SIOUT, features = rownames(data_T3_DEG_c12_HDR_SIOUT))
markers.data_T3_DEG_c12_HDR_SIOUT <- FindMarkers(data_T3_DEG_c12_HDR_SIOUT,
                                                assay = "RNA",
                                                ident.1 = "nc12",
                                                ident.2 = "c12",
                                                logfc.threshold = 0.25,
                                                test.use = "MAST")
EnhancedVolcano(markers.data_T3_DEG_c12_HDR_SIOUT,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(markers.data_T3_DEG_c12_HDR_SIOUT),
                pCutoff = 1e-05,
                FCcutoff = 0.5)

## homo_SIOUT
#RD
data_T3_RD_c12_homo_SIOUT@meta.data$new_group <- "c12"
data_T3_EOE_homo_SIOUT@meta.data$new_group <- "nc12"
data_T3_DEG_c12_homo_SIOUT_RD <- merge(data_T3_RD_c12_homo_SIOUT, data_T3_EOE_homo_SIOUT)
Idents(data_T3_DEG_c12_homo_SIOUT_RD) <- "new_group"
data_T3_DEG_c12_homo_SIOUT_RD <- ScaleData(data_T3_DEG_c12_homo_SIOUT_RD, features = rownames(data_T3_DEG_c12_homo_SIOUT_RD))
markers.data_T3_DEG_c12_homo_SIOUT_RD <- FindMarkers(data_T3_DEG_c12_homo_SIOUT_RD,
                                                 assay = "RNA",
                                                 ident.1 = "nc12",
                                                 ident.2 = "c12",
                                                 logfc.threshold = 0.25,
                                                 test.use = "MAST")
EnhancedVolcano(markers.data_T3_DEG_c12_homo_SIOUT_RD,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(markers.data_T3_DEG_c12_homo_SIOUT_RD),
                pCutoff = 1e-02,
                FCcutoff = 0.5)
#RNP
data_T3_RNP_c12_homo_SIOUT@meta.data$new_group <- "c12"
data_T3_EOE_homo_SIOUT@meta.data$new_group <- "nc12"
data_T3_DEG_c12_homo_SIOUT_RNP <- merge(data_T3_RNP_c12_homo_SIOUT, data_T3_EOE_homo_SIOUT)
Idents(data_T3_DEG_c12_homo_SIOUT_RNP) <- "new_group"
data_T3_DEG_c12_homo_SIOUT_RNP <- ScaleData(data_T3_DEG_c12_homo_SIOUT_RNP, features = rownames(data_T3_DEG_c12_homo_SIOUT_RNP))
markers.data_T3_DEG_c12_homo_SIOUT_RNP <- FindMarkers(data_T3_DEG_c12_homo_SIOUT_RNP,
                                                     assay = "RNA",
                                                     ident.1 = "nc12",
                                                     ident.2 = "c12",
                                                     logfc.threshold = 0.25,
                                                     test.use = "MAST")
EnhancedVolcano(markers.data_T3_DEG_c12_homo_SIOUT_RNP,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(markers.data_T3_DEG_c12_homo_SIOUT_RNP),
                pCutoff = 1e-05,
                FCcutoff = 0.5)

## SIOUT_SIOUT
#RD
data_T3_RD_c12_SIOUT_SIOUT@meta.data$new_group <- "c12"
data_T3_EOE_SIOUT_SIOUT@meta.data$new_group <- "nc12"
data_T3_DEG_c12_SIOUT_SIOUT_RD <- merge(data_T3_RD_c12_SIOUT_SIOUT, data_T3_EOE_SIOUT_SIOUT)
Idents(data_T3_DEG_c12_SIOUT_SIOUT_RD) <- "new_group"
data_T3_DEG_c12_SIOUT_SIOUT_RD <- ScaleData(data_T3_DEG_c12_SIOUT_SIOUT_RD, features = rownames(data_T3_DEG_c12_SIOUT_SIOUT_RD))
markers.data_T3_DEG_c12_SIOUT_SIOUT_RD <- FindMarkers(data_T3_DEG_c12_SIOUT_SIOUT_RD,
                                                     assay = "RNA",
                                                     ident.1 = "nc12",
                                                     ident.2 = "c12",
                                                     logfc.threshold = 0.25,
                                                     test.use = "MAST")
EnhancedVolcano(markers.data_T3_DEG_c12_SIOUT_SIOUT_RD,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(markers.data_T3_DEG_c12_SIOUT_SIOUT_RD),
                pCutoff = 1e-05,
                FCcutoff = 0.5)
#RNP
data_T3_RNP_c12_SIOUT_SIOUT@meta.data$new_group <- "c12"
data_T3_EOE_SIOUT_SIOUT@meta.data$new_group <- "nc12"
data_T3_DEG_c12_SIOUT_SIOUT_RNP <- merge(data_T3_RNP_c12_SIOUT_SIOUT, data_T3_EOE_SIOUT_SIOUT)
Idents(data_T3_DEG_c12_SIOUT_SIOUT_RNP) <- "new_group"
data_T3_DEG_c12_SIOUT_SIOUT_RNP <- ScaleData(data_T3_DEG_c12_SIOUT_SIOUT_RNP, features = rownames(data_T3_DEG_c12_SIOUT_SIOUT_RNP))
markers.data_T3_DEG_c12_SIOUT_SIOUT_RNP <- FindMarkers(data_T3_DEG_c12_SIOUT_SIOUT_RNP,
                                                      assay = "RNA",
                                                      ident.1 = "nc12",
                                                      ident.2 = "c12",
                                                      logfc.threshold = 0.25,
                                                      test.use = "MAST")
EnhancedVolcano(markers.data_T3_DEG_c12_SIOUT_SIOUT_RNP,
                x = "avg_log2FC",
                y = "p_val_adj",
                lab = rownames(markers.data_T3_DEG_c12_SIOUT_SIOUT_RNP),
                pCutoff = 1e-02,
                FCcutoff = 0.5)

### Difference between RNP/RD treatment vs UT in homo_SCD
# ProE/BasoE
marker.RD <- FindMarkers(data_T3_gen_homo_SCD,
                      assay = "RNA",
                      ident.1 = "scHBB_RD_T3",
                      ident.2 = "scHBB_UT_T3",
                      group.by = 'orig.ident',
                      logfc.threshold = 0.25,
                      subset.ident = "ProE/BasoE",
                      test.use = "MAST")
EnhancedVolcano(marker.RD,x = "avg_log2FC",y = "p_val_adj",lab = rownames(marker.RD))
marker.RNP <- FindMarkers(data_T3_gen_homo_SCD,
                         assay = "RNA",
                         ident.1 = "scHBB_RNP_T3",
                         ident.2 = "scHBB_UT_T3",
                         group.by = 'orig.ident',
                         logfc.threshold = 0.25,
                         subset.ident = "ProE/BasoE",
                         test.use = "MAST")
EnhancedVolcano(marker.RNP,x = "avg_log2FC",y = "p_val_adj",lab = rownames(marker.RNP),FCcutoff = 0.2)

# PolyE
marker.RD <- FindMarkers(data_T3_gen_homo_SCD,
                         assay = "RNA",
                         ident.1 = "scHBB_RD_T3",
                         ident.2 = "scHBB_UT_T3",
                         group.by = 'orig.ident',
                         logfc.threshold = 0.25,
                         subset.ident = "PolyE",
                         test.use = "MAST")
EnhancedVolcano(marker.RD,x = "avg_log2FC",y = "p_val_adj",lab = rownames(marker.RD))
marker.RNP <- FindMarkers(data_T3_gen_homo_SCD,
                          assay = "RNA",
                          ident.1 = "scHBB_RNP_T3",
                          ident.2 = "scHBB_UT_T3",
                          group.by = 'orig.ident',
                          logfc.threshold = 0.25,
                          subset.ident = "PolyE",
                          test.use = "MAST")
EnhancedVolcano(marker.RNP,x = "avg_log2FC",y = "p_val_adj",lab = rownames(marker.RNP),FCcutoff = 0.2)

data_T3_gen_homo_SCD@meta.data$celltype <- Idents(data_T3_gen_homo_SCD)
data_T3_gen_homo_SCD_POE <- subset(x = data_T3_gen_homo_SCD, subset = (celltype == "PolyE"))
avg_HBB_genotype_homo_SCD <- AverageExpression(
  data_T3_gen_homo_SCD_POE,
  assays = "RNA",
  features = c("HBB","HBD","HBG1","HBG2","HBM","HBA1","HBA2"),
  group.by = "orig.ident",
  add.ident = NULL,
  slot = "data",
  verbose = TRUE)

data_T3_gen_SI_Out_SI_Out@meta.data$celltype <- Idents(data_T3_gen_SI_Out_SI_Out)
data_T3_gen_SI_Out_SI_Out_POE <- subset(x = data_T3_gen_SI_Out_SI_Out, subset = (celltype == "PolyE"))
avg_HBB_genotype_SI_Out_SI_Out <- AverageExpression(
  data_T3_gen_SI_Out_SI_Out_POE,
  assays = "RNA",
  features = c("HBB","HBD","HBG1","HBG2","HBM","HBA1","HBA2"),
  group.by = "orig.ident",
  add.ident = NULL,
  slot = "data",
  verbose = TRUE)


# Early-OrthoE
marker.RD <- FindMarkers(data_T3_gen_homo_SCD,
                         assay = "RNA",
                         ident.1 = "scHBB_RD_T3",
                         ident.2 = "scHBB_UT_T3",
                         group.by = 'orig.ident',
                         logfc.threshold = 0.25,
                         subset.ident = "Early-OrthE",
                         test.use = "MAST")
EnhancedVolcano(marker.RD,x = "avg_log2FC",y = "p_val_adj",lab = rownames(marker.RD))
marker.RNP <- FindMarkers(data_T3_gen_homo_SCD,
                          assay = "RNA",
                          ident.1 = "scHBB_RNP_T3",
                          ident.2 = "scHBB_UT_T3",
                          group.by = 'orig.ident',
                          logfc.threshold = 0.25,
                          subset.ident = "Early-OrthE",
                          test.use = "MAST")
EnhancedVolcano(marker.RNP,x = "avg_log2FC",y = "p_val_adj",lab = rownames(marker.RNP),FCcutoff = 0.2)
# Late-OrthoE
marker.RD <- FindMarkers(data_T3_gen_homo_SCD,
                         assay = "RNA",
                         ident.1 = "scHBB_RD_T3",
                         ident.2 = "scHBB_UT_T3",
                         group.by = 'orig.ident',
                         logfc.threshold = 0.25,
                         subset.ident = "Late-OrthE",
                         test.use = "MAST")
EnhancedVolcano(marker.RD,x = "avg_log2FC",y = "p_val_adj",lab = rownames(marker.RD))
marker.RNP <- FindMarkers(data_T3_gen_homo_SCD,
                          assay = "RNA",
                          ident.1 = "scHBB_RNP_T3",
                          ident.2 = "scHBB_UT_T3",
                          group.by = 'orig.ident',
                          logfc.threshold = 0.25,
                          subset.ident = "Late-OrthE",
                          test.use = "MAST")
EnhancedVolcano(marker.RNP,x = "avg_log2FC",y = "p_val_adj",lab = rownames(marker.RNP),FCcutoff = 0.2)

VlnPlot(data_T3_gen_homo_SCD,
        assay = "RNA",
        group.by = "orig.ident",
        features = c("HBA1","HBA2","HBB"))
































########################### CLUSTER ONLY W/homo_SCD ####################
data_T3_homo_SCD <- subset(x = data_T3_int_seurat_filtered, subset = Genotype_group == "homo_SCD")
data_T3_homo_SCD <- ScaleData(data_T3_homo_SCD, verbose = FALSE)
data_T3_homo_SCD <- RunPCA(data_T3_homo_SCD, npcs = 30, verbose = FALSE)
data_T3_homo_SCD <- RunUMAP(data_T3_homo_SCD, reduction = "pca", dims = 1:30)
data_T3_homo_SCD <- FindNeighbors(data_T3_homo_SCD, reduction = "pca", dims = 1:30)
data_T3_homo_SCD <- FindClusters(data_T3_homo_SCD, resolution = 0.5)

p1 <- DimPlot(data_T3_homo_SCD, reduction = "umap", group.by = "orig.ident",pt.size = 1,cols = c("red","blue","green"))
p2 <- DimPlot(data_T3_homo_SCD, reduction = "umap", label = TRUE, repel = TRUE)
data_T3_homo_SCD_dimplot <- p1 + p2








#### Analysis with T3_int_seurat_new ####
FeaturePlot(data_T3_int_seurat_new,
            features = c("HBB","HBD","HBG1","HBG2","HBE1","HBA1","HBA2","GYPA","MALAT1"),
            cols = c("grey","#f58231"),
            keep.scale = "all")

##### Mapping genotyping to transcriptome
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `5` = "ori_9")
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `2` = "ori_1")
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `10` = "ori_11")
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `3` = "ori_2+7")
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `9` = "ori_6")
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `6` = "ori_8")
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `0` = "ori_3+5")
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `1` = "ori_0")
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `4` = "ori_4")
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `8` = "ori_12")
data_T3_int_seurat_new <- RenameIdents(object = data_T3_int_seurat_new, `7` = "ori_10")

data_T3_int_seurat_new <- AddMetaData(object = data_T3_int_seurat_new,
                                  metadata = HBB_allele_T3$Genotype_group,
                                  col.name = "Genotype_group")


# Re-order the clusters
my_levels <- c("ori_11","ori_9","ori_1","ori_3+5","ori_0","ori_10","ori_2+7","ori_12","ori_6","ori_4","ori_8","11","12")
Idents(object = data_T3_int_seurat_new) <- factor(Idents(data_T3_int_seurat_new), levels= my_levels)

VlnPlot(data_T3_int_seurat_new,
        features = c("HBB","HBD","HBG1","HBG2","HBE1","HBA1","HBA2","GYPA","MALAT1"),
        idents = c("ori_11","ori_9","ori_1","ori_3+5","ori_0","ori_10","ori_2+7","ori_12","ori_6","ori_4","ori_8"))



DimPlot(data_T3_int_seurat_new,
        reduction = "umap",
        group.by = 'Genotype_group',
        split.by = "orig.ident",
        cols = c('#e6beff', '#808080', '#bcf60c', '#911eb4', '#808000', '#008080', '#000075', '#f032e6', '#ffd8b1', '#4363d8', '#46f0f0', '#f58231', '#aaffc3', '#ffe119','#3cb44b','#e6194b','#fabebe','#9a6324', '#3d8000', '#4f0000', '#231000', '#ac3000', '#f19000','#34b000','#e4b000','#fbe000','#9a6364'),
        pt.size = 1)

#      cols = c('#e6194b', '#3cb44b', '#ffe119', '#4363d8', '#f58231', '#911eb4', '#46f0f0', '#f032e6', '#bcf60c', '#fabebe', '#008080', '#e6beff', '#9a6324', '#fffac8', '#800000', '#aaffc3', '#808000', '#ffd8b1', '#000075', '#808080', '#999999'),
DimPlot(data_T3_int_seurat_new,
        reduction = "umap",
        group.by = 'Genotype_group',
        order = c("LI/SI_Out","LD/SCD","HBD/LD","HBD/SCD","HBD/SI_In","SCD/SI_In","homo_HBD","homo_SCD","HBD/SI_Out","SI_In/SI_In","homo_SI_In","SI_In/SI_Out","LD/SI_In","SCD/SI_Out","homo_LD","homo_SI_Out","SI_Out/SI_Out","LD/SI_Out"),
        pt.size = 1)


################## DEG ANALYSIS ######################
avg_HBB_genotype <- AverageExpression(
  data_T3_int_seurat_new,
  features = "HBB",
  return.seurat = FALSE,
  group.by = "Genotype_group",
  add.ident = NULL,
  slot = "data",
  verbose = TRUE)

ggplot(data=avg_HBB_genotype$RNA) +
  geom_bar(stat="identity", fill="steelblue")

