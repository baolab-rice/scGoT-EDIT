library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpmisc)
library(ggsignif)
library(ggalluvial)
library(VennDiagram)
library(ggVennDiagram)
library(plotly)
library(tidytext) 
library(forcats)
library(ggpubr)
library(rstatix)
library(dplyr)
########## Pilot 2 data ############
table_RNP <- read.csv(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/GoT/7samples/Tables/20230718_raw_HBB_related_genes_expression_RNP.csv", header = TRUE)
rownames(table_RNP) <- table_RNP[['X']]
table_RD <- read.csv(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/GoT/7samples/Tables/20230718_raw_HBB_related_genes_expression_RD.csv", header = TRUE)
rownames(table_RD) <- table_RD[['X']]
table_UT <- read.csv(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/GoT/7samples/Tables/20230718_raw_HBB_related_genes_expression_UT_025quantiled.csv", header = TRUE)
rownames(table_UT) <- table_UT[['X']]

table_RNP <- subset(table_RNP, 
                      (Genotype_group == "homo_SCD"  | 
                      Genotype_group == "SI_In/SI_Out" | 
                      Genotype_group == "SCD/SI_Out" | 
                      Genotype_group == "multi" | 
                      Genotype_group == "SI_Out/SI_Out" | 
                      Genotype_group == "homo_SI_Out") &
                     (celltype != "12" &
                      celltype != "Late-OrthE"))

table_RD <- subset(table_RD, 
                     (Genotype_group == "homo_SCD"  | 
                      Genotype_group == "SI_In/SI_Out" | 
                      Genotype_group == "SCD/SI_Out" | 
                      Genotype_group == "multi" | 
                      Genotype_group == "SI_Out/SI_Out" | 
                      Genotype_group == "homo_SI_Out") &
                     (celltype != "12" &
                      celltype != "Late-OrthE"))

table_UT <- subset(table_UT, 
                     (Genotype_group == "homo_SCD"  | 
                      Genotype_group == "SI_In/SI_Out" | 
                      Genotype_group == "SCD/SI_Out" | 
                      Genotype_group == "multi" | 
                      Genotype_group == "SI_Out/SI_Out" | 
                      Genotype_group == "homo_SI_Out") &
                     (celltype != "12" &
                      celltype != "Late-OrthE"))

table_UT <- subset(table_UT, 
                   (Genotype_group == "homo_SCD"  | 
                      Genotype_group == "SI_In/SI_Out" | 
                      Genotype_group == "SCD/SI_Out" | 
                      Genotype_group == "multi" | 
                      Genotype_group == "SI_Out/SI_Out" | 
                      Genotype_group == "homo_SI_Out") &
                     (celltype != "12"))


graph_RNP <- ggplot(subset(table_RNP, Genotype_group %in% c("homo_SCD","SI_In/SI_Out","SCD/SI_Out","multi","SI_Out/SI_Out","homo_SI_Out")),
                aes(x=HBB, y=alpha)) + 
  stat_binhex(colour='white') + 
  theme_bw() + 
  scale_fill_gradient(low='gray95', high='black') +
  scale_y_continuous(labels = function(x) format(x, scientific = FALSE)) +
  labs(x='HBB', y='Alpha-globins') +
  facet_wrap('Genotype_group')
graph_RNP

graph_RNP <- ggplot(subset(table_RNP, Genotype_group %in% c("homo_SCD","SI_In/SI_Out","SCD/SI_Out","multi","SI_Out/SI_Out","homo_SI_Out")),
                    aes(x=beta, y=alpha, color=celltype)) + 
  geom_point(size = 2, shape = 1) +
  geom_smooth(method = lm, aes (fill = celltype)) + 
  theme_bw() + 
  xlim(0,10000) + 
  ylim(0,1500) + 
  labs(x='Beta-globins', y='Alpha-globins') +
  facet_wrap('Genotype_group')
graph_RNP

graph_RD <- ggplot(subset(table_RD, Genotype_group %in% c("homo_SCD","SI_In/SI_Out","SCD/SI_Out","multi","SI_Out/SI_Out","homo_SI_Out")),
                    aes(x=beta, y=alpha)) + 
  stat_binhex(colour='white') + 
  theme_bw() + 
  scale_fill_gradient(low='gray95', high='black') +
  scale_y_continuous(labels = function(x) format(x, scientific = FALSE)) +
  labs(x='Beta-globins', y='Alpha-globins') +
  facet_wrap('Genotype_group')
graph_RD

graph_RD <- ggplot(subset(table_RD, Genotype_group %in% c("homo_SCD","SI_In/SI_Out","SCD/SI_Out","multi","SI_Out/SI_Out","homo_SI_Out")),
                    aes(x=HBB, y=alpha, color=celltype)) + 
  geom_point(size = 2, shape = 1) +
  #geom_smooth(method = lm, aes (fill = celltype)) + 
  theme_bw() + 
  xlim(0,10000) + 
  ylim(0,1500) + 
  labs(x='Beta-globins', y='Alpha-globins') +
  facet_wrap('Genotype_group')
graph_RD

graph_UT <- ggplot(subset(table_UT, Genotype_group %in% c("homo_SCD","SI_In/SI_Out","SCD/SI_Out","multi","SI_Out/SI_Out","homo_SI_Out")),
                    aes(x=beta, y=alpha)) + 
  stat_binhex(colour='white') + 
  theme_bw() + 
  scale_fill_gradient(low='gray95', high='black') +
  scale_y_continuous(labels = function(x) format(x, scientific = FALSE)) +
  labs(x='Beta-globins', y='Alpha-globins') +
  facet_wrap('Genotype_group')
graph_UT

graph_UT <- ggplot(subset(table_UT, Genotype_group %in% c("homo_SCD","SI_In/SI_Out","SCD/SI_Out","multi","SI_Out/SI_Out","homo_SI_Out")),
                    aes(x=HBB, y=alpha, color=celltype)) + 
  geom_point(size = 1, shape = 1) +
  #geom_smooth(method = lm, aes (fill = celltype)) + 
  theme_bw() + 
  xlim(0,10000) + 
  ylim(0,1500) + 
  labs(x='Beta-globins', y='Alpha-globins') +
  facet_wrap('Genotype_group')
graph_UT

quantile(table_UT[['HBB']], p=c(.25))


graph <- ggplot(subset(table_UT, Genotype_group %in% c("homo_SCD","SI_In/SI_Out","SCD/SI_Out","multi","SI_Out/SI_Out","homo_SI_Out")),
                  aes(x=HBB, y=alpha, color=celltype)) + 
  geom_violin(draw_quantiles = c(.25,.5,.75), linetype=2) +
  geom_violin(fill=NA, size=1.1) +
  labs(x='', y='Daily % of Delayed Flights') +
  theme_bw() +
  facet_wrap('Genotype_group')
graph





########################## scHBB 3rd #########################
########### Pre-process ################
table_3rd <- read.csv(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/HBBs/20241107_HBB_raw_count_in_data_all.csv", header = TRUE)
table_3rd <- data_annotation %>%
  mutate("HBB_HBD" = HBB + HBD) %>%
  mutate("HBB_HBG" = HBB + HBG1 + HBG2) %>%
  mutate("beta"    = HBB + HBD + HBG1 + HBG2) %>%
  mutate("alpha"   = HBA1 + HBA2) %>%
  mutate("HBG"     = HBG1 + HBG2) %>%
  mutate("nCount_noHBB" = nCount_RNA - HBB) %>%
  
  # --- standard CP10K-log normalization (full library size) ---
  mutate("Normalized_HBG1"    = log(HBG1/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBG2"    = log(HBG2/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBG"     = log(HBG/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBB"     = log(HBB/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBD"     = log(HBD/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBA1"    = log(HBA1/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBA2"    = log(HBA2/nCount_RNA*10000+1)) %>%
  mutate("Normalized_alpha"   = log(alpha/nCount_RNA*10000+1)) %>%
  mutate("Normalized_beta"    = log(beta/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBB_HBD" = log(HBB_HBD/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBB_HBG" = log(HBB_HBG/nCount_RNA*10000+1)) %>%
  
  # --- HBB-excluded size factors ---
  mutate("Normalized_HBG1_noHBB"    = log(HBG1/nCount_noHBB*10000+1)) %>%
  mutate("Normalized_HBG2_noHBB"    = log(HBG2/nCount_noHBB*10000+1)) %>%
  mutate("Normalized_HBG_noHBB"     = log(HBG/nCount_noHBB*10000+1)) %>%
  mutate("Normalized_HBD_noHBB"     = log(HBD/nCount_noHBB*10000+1)) %>%
  mutate("Normalized_HBA1_noHBB"    = log(HBA1/nCount_noHBB*10000+1)) %>%
  mutate("Normalized_HBA2_noHBB"    = log(HBA2/nCount_noHBB*10000+1)) %>%
  mutate("Normalized_alpha_noHBB"   = log(alpha/nCount_noHBB*10000+1)) %>%
  mutate("Normalized_beta_noHBB"    = log(beta/nCount_noHBB*10000+1)) %>%
  mutate("Normalized_HBB_HBD_noHBB" = log(HBB_HBD/nCount_noHBB*10000+1)) %>%
  mutate("Normalized_HBB_HBG_noHBB" = log(HBB_HBG/nCount_noHBB*10000+1)) %>%
  mutate("Normalized_HBB_noHBB"     = log(HBB/nCount_noHBB*10000+1)) %>%
  
  # --- ratios (denominator-free, unaffected by size factor) ---
  mutate("A2B_Ratio"             = alpha/beta) %>%
  mutate("A2bg_Ratio"            = alpha/HBB_HBG) %>%
  mutate("A2HBB_Ratio"           = alpha/HBB) %>%
  mutate("Normalized_A2HBB_Ratio" = log10(alpha/HBB)) %>%
  mutate("Normalized_A2B_Ratio"   = log10(alpha/beta))

#!!! be careful to change later annotations
table_3rd$Cell_type[table_3rd$Cell_type == "11"] <- "EI-IE"
table_3rd$Genotype_group[table_3rd$Genotype_group == "NULL/NULL"] <- "HBB-null"
table_3rd$Genotype_group[table_3rd$Genotype_group == "Too_few_reads"] <- "HBB-null"
table_3rd$Genotype_group[table_3rd$Genotype_group == "LD/SCD"] <- "SCD/LD"
table_3rd$Genotype_group[table_3rd$Genotype_group == "LI/SCD"] <- "SCD/LI"
table_3rd$Genotype_group[table_3rd$Genotype_group == "LD/SI_In"] <- "SI_In/LD"
table_3rd$Genotype_group[table_3rd$Genotype_group == "LD/SI_Out"] <- "SI_Out/LD"
table_3rd$Genotype_group[table_3rd$Genotype_group == "LI/SI_Out"] <- "SI_Out/LI"
table_3rd$Genotype_group[table_3rd$Genotype_group == "LI/SI_In"] <- "SI_In/LI"
table_3rd$Genotype_group[table_3rd$Genotype_group == "HBD/HDR"] <- "HDR/HBD"
table_3rd$Cell_type[table_3rd$seurat_clusters == "15"] <- "Unlabeled cluster 15"
table_3rd$Genotype_group[table_3rd$Genotype_group == "homo_SCD" & table_3rd$treatment == "UT"] <- "homo_SCD_UT"

table_all_genotype$Cell_type[table_all_genotype$Cell_type == "11"] <- "EI-IE"
table_all_genotype$Genotype_group[table_all_genotype$Genotype_group == "NULL/NULL"] <- "HBB-null"
table_all_genotype$Genotype_group[table_all_genotype$Genotype_group == "Too_few_reads"] <- "HBB-null"
table_all_genotype$Genotype_group[table_all_genotype$Genotype_group == "LD/SCD"] <- "SCD/LD"
table_all_genotype$Genotype_group[table_all_genotype$Genotype_group == "LI/SCD"] <- "SCD/LI"
table_all_genotype$Genotype_group[table_all_genotype$Genotype_group == "LD/SI_In"] <- "SI_In/LD"
table_all_genotype$Genotype_group[table_all_genotype$Genotype_group == "LD/SI_Out"] <- "SI_Out/LD"
table_all_genotype$Genotype_group[table_all_genotype$Genotype_group == "LI/SI_Out"] <- "SI_Out/LI"
table_all_genotype$Genotype_group[table_all_genotype$Genotype_group == "LI/SI_In"] <- "SI_In/LI"
table_all_genotype$Genotype_group[table_all_genotype$Genotype_group == "HBD/HDR"] <- "HDR/HBD"
table_all_genotype$Cell_type[table_all_genotype$seurat_clusters == "15"] <- "Unlabeled cluster 15"


cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE")

comparisons = list(c("HBB", "alpha"),c("HBB_HBD", "alpha"), c("HBB_HBG", "alpha"),c("beta", "alpha"))
#genotype_groups = c("homo_SCD","homo_SI_In","homo_HDR",
#                   "SI_In/SI_Out","homo_SI_Out","HBB-null","SI_Out/SI_Out",
#                   "HDR/SI_Out","HDR/SCD", "SI_In/SI_In","HDR/SI_In","SCD/SI_Out",
#                    "SCD/SI_In","multi","SI_Out/LD","LD/LD","homo_HBD",
#                    "SI_In/LD","HBD/SI_In","HBD/SI_Out","LD/LD")

genotype_groups_ordered = c("HBD/SI_In", "SCD/SI_In","HDR/SCD","HDR/HBD", "HDR/SI_In", "SI_In/SI_In", "homo_HDR", "homo_SCD", "homo_HBD", 
                            "HBD/SI_Out", "homo_SI_In", "HDR/SI_Out", "SI_In/LD", "SCD/SI_Out", "SI_In/SI_Out", "HDR/LD",
                            "SI_Out/SI_Out", "SI_Out/LD", "homo_LD", "homo_SI_Out", "HBB-null")

colors_subpopulation <- c("ProE" = "#F45E5A","BasoE"="#C18504","Early-PolyE"= "#6BA205", "Late-PolyE" = "#17B555", 
                          "Early-OrthoE" = "#18B3B7", "Mid-OrthoE" = "#1395FF", "Late-OrthoE" = "#B85EFF", "EI-IE" = "#FC41C1")


theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black", size = 12),
        axis.text.y = element_text(face ="bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


################# A/BDG before Cluster 11 appears #################
# UTs homo_SCD_UT across cell types 

cell_type1 <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE")
table_subset <- subset(table_3rd, treatment == "UT")
table_subset <- subset(table_subset, Genotype_group == "homo_SCD_UT")
table_subset <- subset(table_subset, Cell_type %in% cell_type1)

ggplot(table_subset, aes(x=Normalized_HBB, y=Normalized_alpha, color=Cell_type)) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm, aes(fill = Cell_type)) + 
  theme_bw() +
  xlim(3,8) + 
  ylim(2,8) + 
  #  stat_poly_line() +
  #  stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n"))) +
  ggtitle("UT") +
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE")), 
             nrow = 1,
             ncol = 5)


## In Early-PolyE to compare treatment 
table_subset <- subset(table_3rd, Cell_type == "Early-PolyE")

ggplot(table_subset, aes(x=HBB, y=alpha, color=treatment)) + 
  geom_point(size = 0.5, shape = 1) +
  geom_smooth(method = lm, aes(fill = treatment), color = "black", size = 0.5) + 
  theme_bw() +
  scale_color_manual(values = c("UT" = "#00A087", 
                                "R02-RNP" = "#BC3D41",
                                "R02-RD" = "#E87D72",
                                "R66S-RNP" = "#4F7EBB",
                                "R66S-RD" = "#4FADF0")) + 
  xlim(0,6000) + 
  ylim(0,2000) + 
  #stat_poly_line() +
  #stat_poly_eq(use_label(c('eq')),color="black") +
  facet_wrap(~factor(treatment, c("UT","R02-RNP","R02-RD","R66S-RNP","R66S-RD")), 
             nrow = 1,
             ncol = 5)

ggsave(file = "20240708_Late-OrthoE_HBB.pdf",
       path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
       dpi = 300,
       device = 'pdf',
       width = 3000,
       height = 450,
       units = 'px')

ggplot(table_subset, aes(x=beta, y=alpha, color=treatment)) + 
  geom_point(size = 0.5, shape = 1) +
  geom_smooth(method = lm, aes(fill = treatment), color = "black", size = 0.5) + 
  theme_bw() +
  scale_color_manual(values = c("UT" = "#00A087", 
                                "R02-RNP" = "#BC3D41",
                                "R02-RD" = "#E87D72",
                                "R66S-RNP" = "#4F7EBB",
                                "R66S-RD" = "#4FADF0")) + 
  xlim(0,6000) + 
  ylim(0,2000) + 
  #stat_poly_line() +
  #stat_poly_eq(use_label(c('eq')),color="black") +
  facet_wrap(~factor(treatment, c("UT","R02-RNP","R02-RD","R66S-RNP","R66S-RD")), 
             nrow = 1,
             ncol = 5)

ggsave(file = "20240708_Late-OrthoE_beta.pdf",
       path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
       dpi = 300,
       device = 'pdf',
       width = 3000,
       height = 450,
       units = 'px')

## coeffient only
#cell_type1 <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE")
#table_subset <- subset(table_3rd, treatment == "R02-RNP")
#table_subset <- subset(table_subset, Cell_type %in% cell_type1)


#table_long <- table_subset %>%
#  pivot_longer(cols = c(Normalized_A2HBB_Ratio, Normalized_A2B_Ratio), names_to = "Variables", values_to = "Value") %>%
#  mutate(Comparison = interaction(Variables, treatment))

#table_long$Comparison <- factor(table_long$Comparison, levels = c("Normalized_A2HBB_Ratio.UT", "Normalized_A2B_Ratio.UT",
#                                                                  "Normalized_A2HBB_Ratio.R02-RNP", "Normalized_A2B_Ratio.R02-RNP",
#                                                                  "Normalized_A2HBB_Ratio.R02-RD", "Normalized_A2B_Ratio.R02-RD",
#                                                                  "Normalized_A2HBB_Ratio.R66S-RNP", "Normalized_A2B_Ratio.R66S-RNP",
#                                                                  "Normalized_A2HBB_Ratio.R66S-RD", "Normalized_A2B_Ratio.R66S-RD"))



table_long <- table_subset %>%
  pivot_longer(cols = c(A2HBB_Ratio, A2B_Ratio), names_to = "Variables", values_to = "Value") %>%
  mutate(Comparison = interaction(Variables, treatment))

table_long$Comparison <- factor(table_long$Comparison, levels = c("A2HBB_Ratio.UT", "A2B_Ratio.UT",
                                                                   "A2HBB_Ratio.R02-RNP", "A2B_Ratio.R02-RNP",
                                                                   "A2HBB_Ratio.R02-RD", "A2B_Ratio.R02-RD",
                                                                   "A2HBB_Ratio.R66S-RNP", "A2B_Ratio.R66S-RNP",
                                                                   "A2HBB_Ratio.R66S-RD", "A2B_Ratio.R66S-RD"))

ggplot(table_long, aes(x = Comparison, y = Value, fill = Cell_type)) +
  geom_boxplot(position = position_dodge(0.8)) +
  ylim(0, 1) +
  scale_x_discrete(labels = function(x) gsub("\\.", " in ", x)) +
  scale_fill_manual(values = c("ProE" = "#F45E5A","BasoE"="#C18504","Early-PolyE"= "#6BA205", "Late-PolyE" = "#17B555", "Early-OrthoE" = "#18B3B7")) +
  theme_bw() +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

# PDF 6x8 for normalized, 5x8 for non-normalized

ggplot(table_long, aes(x = Comparison, y = Value, fill = treatment)) +
  geom_boxplot(position = position_dodge(0.8)) +
  #ylim(-1.2, 2) +
  coord_cartesian(ylim = c(0, 1)) +
  #scale_y_log10(breaks = c(0.1, 1, 10, 100), labels = c(0.1, 1, 10, 100)) + 
  scale_x_discrete(labels = function(x) gsub("\\.", " in ", x)) +
  scale_fill_manual(values = c("UT" = "#00A087", 
                               "R02-RNP" = "#BC3D41",
                               "R02-RD" = "#E87D72",
                               "R66S-RNP" = "#4F7EBB",
                               "R66S-RD" = "#4FADF0")) +
  theme_bw() +
  xlab(c("1","2","3","4","5","6","7","8","9",'0'))+
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))




ggplot(table_subset, aes(x=Normalized_HBB, y=Normalized_alpha, color=Cell_type)) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm, aes(fill = Cell_type)) + 
  theme_bw() +
  xlim(3,8) + 
  ylim(2,8) + 
  #  stat_poly_line() +
  #  stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n"))) +
  ggtitle("UT") +
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE")), 
             nrow = 1,
             ncol = 5)

# Counts PDF 11x10 landscape

Colors <- c("#C18504","#18B3B7","#6BA205","#17B555" ,"#F45E5A","#B85EFF", "#FC41C1","#1395FF" )
ggplot(table_subset, aes(x=beta, y=alpha, color=Cell_type)) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm, aes(fill = Cell_type)) + 
  theme_bw() +
  scale_color_manual(values = Colors) + 
  xlim(0,6000) + 
  ylim(0,2000) + 
    #stat_poly_line() +
    #stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n")),color="black") +
  ggtitle("R-02 RNP") +
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE")), 
             nrow = 1,
             ncol = 5)

ggsave(file = "R02RNP_A2B_beta.pdf",
       path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
       dpi = 300,
       device = 'pdf',
       width = 4000,
       height = 600,
       units = 'px')


# ProE: -22.6+0.317x, y=-115 + 0.318x
# BasoE: -4.24+0.338x, y = -85.7 + 0.335x
# Early-PolyE: 118+0.282x, 48.6 + 0.284x
# Late-PolyE: 334+0.215x, 201 + 0.235x
# Early-OrthoE: 192+0.278x, -32.8 + 0.316x
# Mid-OrthoE: 163+0.252x, 134+0.249x
# late-OrthoE:680+0.139x, 438+0.193x
# c11: 154+0.24x, 165+0.223x


# genotype group less 500 cells were removed
# vs alpha
for (i in cell_type){
  table_subset <- subset(table_3rd, subset = Cell_type == i)
  table_subset <- subset(table_subset, subset = treatment != "UT")
  table_subset <- subset(table_subset, Genotype_group %in% genotype_groups_ordered)
    
      ggplot(table_subset, aes(x=beta, y=alpha)) + 
        geom_point(size = 1, shape = 1) +
        geom_smooth(method = lm) + 
        theme_bw() +
        xlim(0,6000) + 
        ylim(0,2000) + 
        ggtitle(i) +
        facet_wrap(~factor(Genotype_group, genotype_groups_ordered), 
                   nrow = 3,
                   ncol = 7)
      
      filename <- paste("scHBB_3rd_",i,"_beta_vs_alpha_20240718.pdf",sep='')
      
      ggsave(file = filename,
             path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Main_Figure3/Supp',
             dpi = 300,
             device = 'pdf',
             width = 3200,
             height = 2400,
             units = 'px')
      
}

# Group by genotypes     
#      ggplot(table_subset, aes(x=treatment, y=beta/alpha, color=treatment)) + 
#        geom_violin() +
#        geom_jitter(height = 0, width = 0.25, size = 0.3) +
#        theme_bw() +
#        theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) + 
#        ylim(0,10) + 
#        facet_wrap(~factor(Genotype_group, c("homo_HDR","homo_HBD","homo_SCD","HDR/SCD","homo_SI_In","HDR/SI_In",
#                                             "HBD/SI_In","SCD/SI_In","SI_In/SI_In","HDR/SI_Out","HBD/SI_Out","SCD/SI_Out",
#                                             "SI_Out/SI_Out","SI_Out/LD","LD/LD","homo_SI_Out","LD/LD","HBB-null"
#                                             "SI_In/SI_Out","SI_In/LD","SI_Out/LD")), 
#                   nrow = 6)
#      
#      #facet_wrap(~factor(Genotype_group, c("homo_HDR","homo_HBD","homo_SCD","HDR/SCD",
#       #                                    "homo_SI_In","HDR/SI_In","HBD/SI_In","SCD/SI_In",
#        #                                   "SI_In/SI_In","HDR/SI_Out","HBD/SI_Out","SCD/SI_Out",
#         #                                  "homo_SI_Out","SI_Out/SI_Out","SI_In/SI_Out","multi",
#          #                                 "LD/LD","SI_In/LD","SI_Out/LD","HBB-null"))
#                 
#      filename <- paste("scHBB_3rd_",i,"_beta_vs_alpha_violinplot_20240315.png",sep='')
#      
#      ggsave(file = filename,
#             path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
#             dpi = 300,
#             device = 'png',
#             width = 3200,
#             height = 2400,
#             units = 'px')
#}

genotype_groups = c("SI_Out/SI_Out","SI_Out/LD","LD/LD","homo_SI_Out","LD/LD","HBB-null")

# genotype group less 500 cells were removed
# vs alpha
for (i in cell_type){
  table_subset <- subset(table_3rd, subset = Cell_type == i)
  table_subset <- subset(table_subset, Genotype_group %in% genotype_groups)
  
  ggplot(table_subset, aes(x=HBB, y=alpha, color=treatment)) + 
    geom_point(size = 1, shape = 1) +
    geom_smooth(method = lm, aes(fill = treatment)) + 
    theme_bw() +
    xlim(0,6000) + 
    ylim(0,2000) + 
    ggtitle(i) +
    facet_wrap(~factor(Genotype_group, c("SI_Out/SI_Out","SI_Out/LD","LD/LD","homo_SI_Out","LD/LD","HBB-null")), 
               ncol = 6)
  
  filename <- paste("scHBB_3rd_",i,"_HBB_vs_alpha_20240315.png",sep='')
  
  ggsave(file = filename,
         path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
         dpi = 300,
         device = 'png',
         width = 4800,
         height = 600,
         units = 'px')
  
}

## added homo_SCD_UT lines
table_s <- table_3rd %>%
  filter(treatment != "UT") %>%
  mutate(Genotype_group = ifelse(Genotype_group == "HBB-null", "HBB-null", Genotype_group)) %>%
  mutate(Genotype_group = ifelse(Genotype_group == "SI_Out/LD", "SI_Out/LD", Genotype_group)) %>%
  mutate(Genotype_group = ifelse(Genotype_group == "SI_Out/LI", "SI_Out/LI", Genotype_group)) 
  

genotype_groups = c("SI_Out/SI_Out","SI_Out/LD","homo_SI_Out","homo_LD","HBB-null")
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE")
abs_HBB <- c(-22.6, 0.317, -4.24, 0.338, 118, 0.282, 334, 0.215, 192, 0.278, 163, 0.252, 680, 0.139, 154, 0.24)
abs <- c(-115, 0.318, -85.7, 0.335, 48.6, 0.284, 201, 0.235, -32.8, 0.316, 134, 0.249, 438, 0.193, 165, 0.223)


# genotype group less 500 cells were removed
# vs alpha
j = 1
for (i in cell_type){
  
  table_subset <- subset(table_s, subset = Cell_type == i)
  table_subset <- subset(table_subset, Genotype_group %in% genotype_groups)
  
  ggplot(table_subset, aes(x=HBB, y=alpha, color = Genotype_group)) + 
    geom_point(size = 0.5, shape = 1) +
    geom_smooth(method = lm) + 
    geom_abline(intercept = abs_HBB[j], slope = abs_HBB[j+1], color = "#00A087", linewidth = 1 ) +
    xlim(0,6000) + 
    ylim(0,2000) + 
    #ggtitle(i) +
    theme_bw() +
    facet_wrap(~factor(Genotype_group, genotype_groups), 
               ncol = 5) +
    scale_color_manual(values = c("grey","#E64B35","#3C5488","#3C5488","#3C5488")) + 
    xlab("HBB") + 
    ylab("HBA")

    #theme(panel.grid.major = element_blank(),
    #      panel.grid.minor = element_blank())
    
  
  filename <- paste("scHBB_3rd_",i,"_SI_HBB_vs_alpha_20240617.pdf",sep='')
  
  ggsave(file = filename,
         path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
         dpi = 300,
         device = 'pdf',
         width = 3000,
         height = 450,
         units = 'px')
  
  j = j+2
  
}


## Genotype comparison in Early PolyE
table_subset1 <- subset(table_3rd, subset = (Cell_type == "Mid-OrthoE" && treatment == "UT"))
table_subset2 <- subset(table_3rd, subset = Cell_type == "Mid-OrthoE")
table_subset2 <- subset(table_subset2, subset = treatment %in% c("R66S-RNP","R66S-RD","R02-RNP","R02-RD"))
table_subset <- rbind(table_subset1, table_subset2)
table_subset <- subset(table_subset, Genotype_group %in% c("homo_SCD","homo_SI_In","SI_In/SI_In","SI_In/SI_Out","SI_Out/SI_Out","homo_SI_Out"))

ggplot(table_subset, aes(x=beta, y=alpha, color=Genotype_group)) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm, aes(fill = Genotype_group)) + 
  theme_bw() +
  xlim(0,6000) + 
  ylim(0,2000) 

########### Two clusters in late-orthE #############
# HBB vs HBG in late orthoE
late_orthoEs <- c("13")
for (i in late_orthoEs){
  table_subset <- subset(table_3rd, subset = seurat_clusters == i)
  table_subset <- subset(table_subset, Genotype_group %in% genotype_groups)
  #table_subset <- subset(table_subset, treatment == "R02-RNP")
  
  ggplot(table_subset, aes(x=HBB, y=HBG, color=treatment)) + 
    geom_point(size = 1, shape = 1) +
    geom_smooth(method = lm, aes(fill = treatment)) + 
    theme_bw() +
    xlim(0,6000) + 
    ylim(0,3000) + 
    ggtitle(i) +
    facet_wrap(~factor(Genotype_group, c("homo_HDR","homo_HBD","homo_SCD","HDR/SCD",
                                         "homo_SI_In","HDR/SI_In","HBD/SI_In","SCD/SI_In",
                                         "SI_In/SI_In","HDR/SI_Out","HBD/SI_Out","SCD/SI_Out",
                                         "homo_SI_Out","SI_Out/SI_Out","SI_In/SI_Out","multi",
                                         "LD/LD","SI_In/LD","SI_Out/LD","HBB-null")), 
               nrow = 5,
               ncol = 4)
  
  filename <- paste("scHBB_3rd_",i,"_HBB_vs_HBG.png",sep='')
  
  ggsave(file = filename,
         path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
         dpi = 300,
         device = 'png',
         width = 3200,
         height = 2400,
         units = 'px')
  
  ggplot(table_subset, aes(x=treatment, y=HBB/HBG, color=treatment)) + 
    geom_violin() +
    geom_jitter(height = 0, width = 0.25, size = 0.3) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) + 
    ylim(0,10) + 
    facet_wrap(~factor(Genotype_group, c("homo_HDR","homo_HBD","homo_SCD","HDR/SCD",
                                         "homo_SI_In","HDR/SI_In","HBD/SI_In","SCD/SI_In",
                                         "SI_In/SI_In","HDR/SI_Out","HBD/SI_Out","SCD/SI_Out",
                                         "homo_SI_Out","SI_Out/SI_Out","SI_In/SI_Out","multi",
                                         "LD/LD","SI_In/LD","SI_Out/LD","HBB-null")),
               nrow = 5,
               ncol = 4)
  
  filename <- paste("scHBB_3rd_",i,"_HBB_vs_HBG_violinplot.png",sep='')
  
  ggsave(file = filename,
         path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
         dpi = 300,
         device = 'png',
         width = 3200,
         height = 2400,
         units = 'px')
}


table_subset <- subset(table_3rd, subset = Cell_type %in% cell_type)

ggplot(table_subset, aes(x=treatment, y=log(HBG), color=treatment)) + 
    geom_violin() +
    geom_jitter(height = 0, width = 0.25, size = 0.3) +
    theme_bw() +
    ylim(0,10) +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) + 
    facet_wrap(~factor(Cell_type))
  
  filename <- "HBG2_12_13.png"
  
  ggsave(file = filename,
         path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
         dpi = 300,
         device = 'png',
         width = 3200,
         height = 1200,
         units = 'px')



filename <- paste("scHBB_3rd_UT_homo_SCD_beta_vs_alpha.png",sep='')

ggsave(file = filename,
       path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
       dpi = 300,
       device = 'png',
       width = 2800,
       height = 2400,
       units = 'px')


## In late-orthoEs 
#### HBG low
table_3rd <- subset(table_3rd, Cell_type %in% c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))
data_subset <- subset(table_3rd, subset = seurat_clusters == "12")
#data_subset <- subset(table_3rd, subset = treatment == "R02-RNP")

data_subset$Genotype_group = with(data_subset, reorder(Genotype_group, Normalized_HBB, nmedian))
color_HBG_low <- c("#F39B7F",
                   "#B09C85",
                   "#00A087",
                   "#00A087",
                   "#B09C85",
                   "#00A087",
                   "#91D1C2",
                   "#B09C85",
                   "#F39B7F",
                   "#B09C85",
                   "#F39B7F",
                   "#B09C85",
                   "#00A087",
                   "#91D1C2")
ggplot(subset(data_subset, !(Genotype_group %in% c("HBD/LI",
                                                   "LD/SCD",
                                                   "SI_In/LD",
                                                   "HBD/LD",
                                                   "HDR/LI",
                                                   "HDR/LD",
                                                   "LD/LD",
                                                   "HBB-null",
                                                   "HBD/SI_Out",
                                                   "multi",
                                                   "HBD/SCD",
                                                   "SI_In/LD",
                                                   "homo_SI_Out",
                                                   "HDR/LI",
                                                   "homo_LD"))), 
       aes(x = Genotype_group, y = Normalized_HBG, fill = Genotype_group)) + 
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1) + 
  xlab("")+
  ylab("")+
  scale_fill_manual(values=color_HBG_low) +
  #scale_color_manual(values="#555555") +
  ylim(0,9) + # 4-9 for normalized HBB; 0-9 for normalized HBG; -2-2 for A/BDG ratio
  #geom_jitter(height = 0, width = 0.25, size = 0.3, color = "#555555") +
  #stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
  #             geom = "crossbar", width = 0.5, color = "#555555") + 
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

# PDF 8 x 3



data_subset$Genotype = with(data_subset, reorder(Genotype, beta, median))

ggplot(data_subset, 
       aes(x = Genotype, y = beta, color=Genotype)) + 
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))

#### HBG high
table_3rd <- subset(table_3rd, Cell_type %in% c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))
data_subset <- subset(table_3rd, subset = seurat_clusters == "13")


nmedian <- function(x) {
  -1*median(x) 
}

data_subset$Genotype_group = with(data_subset, reorder(Genotype_group, Normalized_HBB, nmedian))

table <- data_subset %>%
  group_by(Genotype_group) %>%
  tally()
color_HBG_high <- c("#00A087",
                    "#B09C85",
                    "#00A087",
                    "#B09C85",
                    "#F39B7F",
                    "#B09C85",
                    "#00A087",
                    "#B09C85",
                    "#91D1C2",
                    "#00A087",
                    "#F39B7F",
                    "#F39B7F",
                    "#3C5488",
                    "#3C5488",
                    "#DBDBDB"
)
ggplot(subset(data_subset, !(Genotype_group %in% c("LD/SCD", # how many?
                                                   "HBD/LD",
                                                   "LI/SI_In",
                                                   "HDR/LD",
                                                   "SI_Out/LI",
                                                   "HBD/SCD",
                                                   "homo_LI",
                                                   "SI_Out/LD",
                                                   "HDR/HBD",
                                                   "multi",
                                                   "HBD/SI_Out",
                                                   "SI_In/LD",
                                                   "HBD/SI_In",
                                                   "homo_LD",
                                                   "HBD/LI"))), 
       aes(x = Genotype_group, y = Normalized_HBG, fill = Genotype_group)) +
  xlab("")+
  ylab("")+
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1) + 
  scale_fill_manual(values=color_HBG_high) +
  ylim(0,9) + # 4-9 for normalized HBB; 0-9 for normalized HBG; -2-0 for A/BDG ratio
  #geom_jitter(height = 0, width = 0.25, size = 0.3, color = "black") +
  #stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
  #             geom = "crossbar", width = 0.5, color = "#555555") + 
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


data_subset$Genotype = with(data_subset, reorder(Genotype, beta, median))

ggplot(data_subset, 
       aes(x = Genotype, y = beta, color=Genotype)) + 
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))

########## Specific SIs that high freq in c11 ############
table_3rd_ori <- table_3rd
table_3rd <- subset(table_3rd, Cell_type %in% c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))
table_3rd$Cell_type <- factor(table_3rd$Cell_type, levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-1_119:120"), aes(x = Cell_type, y = Normalized_HBG, color = Cell_type, fill = Cell_type)) + 
  geom_violin(color="black") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5) +
  theme_bw() +
  xlab("") +
  ylab("") +
  scale_fill_manual(values = colors_subpopulation) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-1_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-8_117:125"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="black") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-8_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-26_114:140"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="black") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-26_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-2_116:118"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="black") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-2_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-13_113:126"), aes(x = Cell_type, y = log((HBG+1)/nCount_RNA), color=Cell_type, fill = Cell_type)) + 
  geom_violin(colors = c("")) + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(-10,-1) +
  theme_bw()

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-13.pdf',
       dpi = 300,
       device = 'pdf',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-16_114:130"), aes(x = Cell_type, y = log((HBG+1)/nCount_RNA), color=Cell_type, fill = Cell_type)) + 
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(-10,-1) +
  theme_bw() 

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-16.pdf',
       dpi = 300,
       device = 'pdf',
       width = 2400,
       height = 1200,
       units = 'px')

#
Colors <- c("#F45E5A","#C18504", "#6BA205", "#17B555", "#18B3B7", "#1395FF", "#B85EFF", "#FC41C1")
Colors2 <- c("#F45E5A","#C18504", "#6BA205", "#17B555", "#18B3B7", "#1395FF","#FC41C1")

ggplot(subset(table_3rd, Genotype == "homo_SI_In-9_127:136"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="black") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R02-9_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-8_129:137"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="black") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R02-8_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 2400,
       height = 1200,
       units = 'px')
Colors <- c("#F45E5A","#C18504", "#6BA205", "#17B555", "#18B3B7", "#1395FF", "#FC41C1")
subset_SI <- subset(table_3rd, (Genotype == "homo_SI_Out+1_135:136")) 
subset_SI <- subset(subset_SI, Cell_type != "Late-OrthoE")
subset_SI$Cell_type <- factor(subset_SI$Cell_type, levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "EI-IE"))


ggplot(subset_SI, aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="black") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5) +
  scale_fill_manual(values = Colors) + 
  scale_color_manual(values = Colors) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R02+1_2_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out+2_136:138"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="black") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R02+2_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 2400,
       height = 1200,
       units = 'px')






########### BACKUP CODE 1 ################

data_subset1 <- subset(table_3rd, subset = treatment == "UT")
data_subset1 <- subset(data_subset1, subset = (Genotype_group == "homo_SCD"))
data_subset2 <- subset(table_3rd, subset = ((Genotype_group == "homo_HDR") | (Genotype_group == "HDR/SCD") | (Genotype_group == "homo_HBD")))
data_subset <- rbind(data_subset1, data_subset2)

ggplot(data_subset, aes(x = Genotype_group, y = log((HBG+1)/nCount_RNA), color=Genotype_group)) + 
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5, color = "black") + 
  ylim(-10,-1) + 
  theme_bw() + 
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE")), 
             nrow = 4,
             ncol = 2)
  
ggplot(data_subset, aes(x = Genotype_group, y = log(HBB/nCount_RNA), color=Genotype_group)) + 
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5, color = "black") + 
  ylim(-5,0) + 
  theme_bw() + 
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE")), 
             nrow = 4,
             ncol = 2)

ggplot(data_subset, aes(x = Genotype_group, y = log(HBB/nCount_RNA), color=Genotype_group)) + 
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
               geom = "crossbar", width = 0.5, color = "black") + 
  ylim(-5,0) + 
  theme_bw() + 
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE")), 
             nrow = 4,
             ncol = 2)


ggplot(subset(table_3rd, (treatment == "UT") & (Genotype_group == "homo_SCD_UT") ), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type)) + 
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5, color = "black") + 
  ylim(0,8) + 
  theme_bw()



############## Stats Analysis #############
library(dplyr)

metadata_all <- read.csv(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240304_data_all_metadata_genotyped_annotated.csv', header = TRUE)
metadata_all <- as.data.frame(metadata_all)

origs1 <- c(
"scHBB_D04_1_R66",
"scHBB_D07_1_R66",
"scHBB_D10_1_R66",
"scHBB_D13_1_R66")


origs2 <- c(
"scHBB_D04_2_R66",
"scHBB_D07_2_R66",
"scHBB_D10_2_R66",
"scHBB_D13_2_R66")

origs3 <- c(
"scHBB_D04_3_R02",
"scHBB_D07_3_R02",
"scHBB_D10_3_R02",
"scHBB_D13_3_R02")

origs4 <- c(

  "scHBB_D04_4_R02",
  "scHBB_D07_4_R02",
  "scHBB_D10_4_R02",
  "scHBB_D13_4_R02")

origs5 <- c(
"scHBB_D04_5_MOC",
"scHBB_D07_5_MOC",
"scHBB_D10_5_MOC",
"scHBB_D13_5_MOC")

genotype_groups <- c("homo_SCD", 
                     "SI_In/SI_In", 
                     "homo_SI_In", 
                     "SI_In/SI_Out", 
                     "SI_Out/SI_Out", 
                     "homo_SI_Out")

for (i in genotype_groups){
  print(i)
  
  totals <- tibble(
    Cell_type = c("BFU-E/CFU-E",
                   "ProE",
                   "BasoE",
                   "Early-PolyE",
                   "Late-PolyE",
                   "Early-OrthoE",
                   "Mid-OrthoE",
                   "Late-OrthoE",
                   "EI-IE")
  )
  
  for (j in origs5){
    
    nam <- paste(i,j, sep = "_")
    
    nam <- metadata_all %>%
      filter(orig.ident == j) %>%
      filter(Cell_type %in% c("BFU-E/CFU-E",
                              "ProE",
                              "BasoE",
                              "Early-PolyE",
                              "Late-PolyE",
                              "Early-OrthoE",
                              "Mid-OrthoE",
                              "Late-OrthoE",
                              "EI-IE")) %>%
      filter(Genotype_group == i) %>%
      group_by(Cell_type) %>%
      arrange(.by_group=TRUE) %>%
      tally()
    
      totals <- left_join(totals, nam, by = join_by(Cell_type == Cell_type))
    }
  totals[is.na(totals)] <- 0
  
  print(totals)
}

NULLs <- metadata_all %>%
  filter(treatment == "UT") %>%
  filter(Genotype_group == "HBB-null") %>%
  group_by(orig.ident) %>%
  tally()

metadata_all %>%
  filter(treatment == "UT") %>%
  group_by(orig.ident) %>%
  tally()
  
# all cells
results <- table_all_genotype %>%
  group_by(orig.ident)%>%
  count()

# cells in erythroid
results <- table_all_genotype %>%
  filter(Cell_type %in% cell_type) %>%
  group_by(orig.ident)%>%
  count()

# unique genotypes
results <- table_all_genotype %>%
  filter(Cell_type %in% cell_type) %>%
  group_by(orig.ident, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  filter(Genotype != "NULL/NULL") %>%
  group_by(orig.ident) %>%
  count()

# unique genotype list
results <- table_all_genotype %>%
  filter(Cell_type %in% cell_type) %>%
  group_by(treatment, Day, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  filter(Genotype != "NULL/NULL") 

table_all_genotype %>%
  filter(Cell_type %in% cell_type) %>%
  group_by(treatment, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  filter(Genotype != "NULL/NULL") %>%
  group_by(treatment) %>%
  count()

write.table(results, file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/Manuscript/Tables/Cell_per_sample.csv', sep = ',')
###### Stats for unique genotype
# R66S RNP
# 104 45.2%
metadata_all %>%
  filter(treatment == "R66S-RNP") %>%
  filter(orig.ident == "scHBB_D07_1_R66") %>%
  filter(Genotype_group == "SI_In/SI_In") %>%
  group_by(Genotype) %>%
  tally()

# 57
metadata_all %>%
  filter(treatment == "R66S-RNP") %>%
  filter(orig.ident == "scHBB_D13_1_R66") %>%
  filter(Genotype_group == "SI_In/SI_In") %>%
  group_by(Genotype) %>%
  tally()

# 254 51.2%
metadata_all %>%
  filter(treatment == "R66S-RNP") %>%
  filter(orig.ident == "scHBB_D07_1_R66") %>%
  filter(Genotype_group == "SI_Out/SI_Out") %>%
  group_by(Genotype) %>%
  tally()

# 124
metadata_all %>%
  filter(treatment == "R66S-RNP") %>%
  filter(orig.ident == "scHBB_D13_1_R66") %>%
  filter(Genotype_group == "SI_Out/SI_Out") %>%
  group_by(Genotype) %>%
  tally()


# R02 RNP
# 84
metadata_all %>%
  filter(treatment == "R02-RNP") %>%
  filter(orig.ident == "scHBB_D07_3_R02") %>%
  filter(Genotype_group == "SI_In/SI_In") %>%
  group_by(Genotype) %>%
  tally()

# 53
metadata_all %>%
  filter(treatment == "R02-RNP") %>%
  filter(orig.ident == "scHBB_D13_3_R02") %>%
  filter(Genotype_group == "SI_In/SI_In") %>%
  group_by(Genotype) %>%
  tally()

# 188
metadata_all %>%
  filter(treatment == "R02-RNP") %>%
  filter(orig.ident == "scHBB_D07_3_R02") %>%
  filter(Genotype_group == "SI_Out/SI_Out") %>%
  group_by(Genotype) %>%
  tally()

# 102
metadata_all %>%
  filter(treatment == "R02-RNP") %>%
  filter(orig.ident == "scHBB_D13_3_R02") %>%
  filter(Genotype_group == "SI_Out/SI_Out") %>%
  group_by(Genotype) %>%
  tally()


# t-test for R-66S vs R-02 comparison
mean_ratios<-table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  group_by(Cell_type, treatment) %>%
  summarise(mean_ratio = mean(A2B_Ratio),
          t_test_result = t.test(A2B_Ratio ~ treatment))

for (i in cell_type){
  table_subset <- subset(table_3rd, subset = Cell_type == i)
  table_subset <- subset(table_subset, subset = treatment %in% c("R66S-RNP", "R02-RNP"))
  table_subset <- table_subset %>%
    drop_na(A2B_Ratio) %>%
    filter(A2B_Ratio != Inf)
  t_test_result <- t.test(A2B_Ratio ~ treatment, data = table_subset)
  print(i)
  print(t_test_result)
}
  
mean_HBB<-table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  group_by(Cell_type, treatment) %>%
  summarise(mean_ratio = mean(Normalized_HBB))

for (i in cell_type){
  table_subset <- subset(table_3rd, subset = Cell_type == i)
  table_subset <- subset(table_subset, subset = treatment %in% c("R66S-RNP", "R02-RNP"))
  table_subset <- table_subset %>%
    drop_na(Normalized_HBB) %>%
    filter(Normalized_HBB != Inf)
  t_test_result <- t.test(Normalized_HBB ~ treatment, data = table_subset)
  print(i)
  print(t_test_result)
}





############### HBB vs HBG induction ####################

table_3rd <- table_3rd_ori

# Search homo_SI in table_3rd and return rows
genotypes_homo <- table_3rd[grep("homo_SCD", table_3rd$Genotype), ]
genotypes_homo <- subset(genotypes_homo, subset = treatment == "UT")
genotypes_homo <- subset(genotypes_homo, subset = Cell_type == "Early-PolyE")
genotypes_homo <- subset(genotypes_homo, subset = HBG > 10)
genotypes_homo <- subset(genotypes_homo, subset = HBD > 10)
genotypes_homo <- subset(genotypes_homo, subset = HBB > 10)

ggplot(genotypes_homo, aes(x=log((HBD+HBB+1)/nCount_RNA), y=log((HBG+1)/nCount_RNA))) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm) + 
  stat_poly_line() +
  stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n"))) +
  theme_bw()



genotypes_homo <- table_3rd[grep("homo_SI", table_3rd$Genotype), ]

table_homo_SI_mean_and_median <- setNames(data.frame(matrix(ncol = 11, nrow = 0)), 
                                          c("Genotype", "HBB_mean", "HBB_median",
                                                        "HBD_mean", "HBD_median",
                                                        "HBG_mean", "HBG_median",
                                                        "alpha_mean", "alpha_median",
                                                        "Count", "treatment"))

table_homo_SI_mean_and_median$Genotype <- as.character(table_homo_SI_mean_and_median$Genotype)
table_homo_SI_mean_and_median$treatment <- as.character(table_homo_SI_mean_and_median$treatment)
table_homo_SI_mean_and_median$HBB_mean <- as.double(table_homo_SI_mean_and_median$HBB_mean)
table_homo_SI_mean_and_median$HBB_median <- as.double(table_homo_SI_mean_and_median$HBB_median)
table_homo_SI_mean_and_median$HBD_mean <- as.double(table_homo_SI_mean_and_median$HBD_mean)
table_homo_SI_mean_and_median$HBD_median <- as.double(table_homo_SI_mean_and_median$HBD_median)
table_homo_SI_mean_and_median$HBG_mean <- as.double(table_homo_SI_mean_and_median$HBG_mean)
table_homo_SI_mean_and_median$HBG_median <- as.double(table_homo_SI_mean_and_median$HBG_median)
table_homo_SI_mean_and_median$alpha_mean <- as.double(table_homo_SI_mean_and_median$alpha_mean)
table_homo_SI_mean_and_median$alpha_median <- as.double(table_homo_SI_mean_and_median$alpha_median)

for (genotype in unique(genotypes_homo$Genotype)){
  data_subset <- subset(table_3rd, subset = Genotype == genotype)
  if (nrow(data_subset) > 200) {
    HBB_mean_ <- mean(data_subset$HBB/data_subset$nCount_RNA)
    HBB_median_ <- median(data_subset$HBB/data_subset$nCount_RNA) 
    HBD_mean_ <- mean(data_subset$HBD/data_subset$nCount_RNA)
    HBD_median_ <- median(data_subset$HBD/data_subset$nCount_RNA)
    HBG_mean_ <- mean(data_subset$HBG/data_subset$nCount_RNA)
    HBG_median_ <- median(data_subset$HBG/data_subset$nCount_RNA)
    alpha_mean_ <- mean(data_subset$alpha/data_subset$nCount_RNA)
    alpha_median_ <- median(data_subset$alpha/data_subset$nCount_RNA)
    
    table_homo_SI_mean_and_median <- add_row(table_homo_SI_mean_and_median,Genotype = genotype, 
            HBB_mean = HBB_mean_, HBB_median = HBB_median_, 
            HBD_mean = HBD_mean_, HBD_median = HBD_median_, 
            HBG_mean = HBG_mean_, HBG_median = HBG_median_, 
            alpha_mean = alpha_mean_, alpha_median = alpha_median_, 
            Count = nrow(data_subset), treatment = data_subset$treatment[1]) 
    
  }
}

table_homo_SI_mean_and_median <- table_homo_SI_mean_and_median[order(table_homo_SI_mean_and_median$HBB_mean, decreasing = TRUE), ]

## HBB_mean and HBG_median correlation
ggplot(table_homo_SI_mean_and_median, aes(x=log(HBB_mean), y=log(HBG_mean))) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm) + 
  stat_poly_line() +
  stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n")))


## HBB and HBG level


genotypes_homo_subset <- subset(genotypes_homo, Genotype %in% table_homo_SI_mean_and_median$Genotype)
genotypes_homo_subset$Genotype = with(genotypes_homo_subset, reorder(Genotype, Normalized_HBG, nmedian))

ggplot(genotypes_homo_subset, aes(x=Genotype, y=Normalized_HBG)) + 
  geom_boxplot() +
  geom_jitter(size = 0.1, alpha = 0.5) + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  facet_wrap(~Cell_type, 
             nrow = 2)


# Search LD/LD in table_3rd and return rows
genotypes_homo_LD <- table_3rd[grep("homo_LD", table_3rd$Genotype), ]

table_homo_LD_mean_and_median <- setNames(data.frame(matrix(ncol = 11, nrow = 0)), 
                                          c("Genotype", "HBB_mean", "HBB_median",
                                            "HBD_mean", "HBD_median",
                                            "HBG_mean", "HBG_median",
                                            "alpha_mean", "alpha_median",
                                            "Count", "treatment"))

table_homo_LD_mean_and_median$Genotype <- as.character(table_homo_LD_mean_and_median$Genotype)
table_homo_LD_mean_and_median$treatment <- as.character(table_homo_LD_mean_and_median$treatment)
table_homo_LD_mean_and_median$HBB_mean <- as.double(table_homo_LD_mean_and_median$HBB_mean)
table_homo_LD_mean_and_median$HBB_median <- as.double(table_homo_LD_mean_and_median$HBB_median)
table_homo_LD_mean_and_median$HBD_mean <- as.double(table_homo_LD_mean_and_median$HBD_mean)
table_homo_LD_mean_and_median$HBD_median <- as.double(table_homo_LD_mean_and_median$HBD_median)
table_homo_LD_mean_and_median$HBG_mean <- as.double(table_homo_LD_mean_and_median$HBG_mean)
table_homo_LD_mean_and_median$HBG_median <- as.double(table_homo_LD_mean_and_median$HBG_median)
table_homo_LD_mean_and_median$alpha_mean <- as.double(table_homo_LD_mean_and_median$alpha_mean)
table_homo_LD_mean_and_median$alpha_median <- as.double(table_homo_LD_mean_and_median$alpha_median)

for (genotype in unique(genotypes_homo_LD$Genotype)){
  data_subset <- subset(table_3rd, subset = Genotype == genotype)
  if (nrow(data_subset) > 5) {
    HBB_mean_ <- mean(data_subset$HBB/data_subset$nCount_RNA)
    HBB_median_ <- median(data_subset$HBB/data_subset$nCount_RNA) 
    HBD_mean_ <- mean(data_subset$HBD/data_subset$nCount_RNA)
    HBD_median_ <- median(data_subset$HBD/data_subset$nCount_RNA)
    HBG_mean_ <- mean(data_subset$HBG/data_subset$nCount_RNA)
    HBG_median_ <- median(data_subset$HBG/data_subset$nCount_RNA)
    alpha_mean_ <- mean(data_subset$alpha/data_subset$nCount_RNA)
    alpha_median_ <- median(data_subset$alpha/data_subset$nCount_RNA)
    
    table_homo_LD_mean_and_median <- add_row(table_homo_LD_mean_and_median,Genotype = genotype, 
                                             HBB_mean = HBB_mean_, HBB_median = HBB_median_, 
                                             HBD_mean = HBD_mean_, HBD_median = HBD_median_, 
                                             HBG_mean = HBG_mean_, HBG_median = HBG_median_, 
                                             alpha_mean = alpha_mean_, alpha_median = alpha_median_, 
                                             Count = nrow(data_subset), treatment = data_subset$treatment[1]) 
    
  }
}

table_homo_LD_mean_and_median <- table_homo_LD_mean_and_median[order(table_homo_LD_mean_and_median$HBG_mean, decreasing = TRUE), ]

## HBB_mean and HBG_median correlation
ggplot(table_homo_LD_mean_and_median, aes(x=log(HBB_mean), y=log(HBG_mean))) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm) + 
  stat_poly_line() +
  stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n"))) +
  theme_bw()


## HBB and HBG level


genotypes_homo_LD_subset <- subset(genotypes_homo_LD, Genotype %in% table_homo_LD_mean_and_median$Genotype)
genotypes_homo_LD_subset$Genotype = with(genotypes_homo_LD_subset, reorder(Genotype, Normalized_HBB, nmean))

ggplot(genotypes_homo_LD_subset, aes(x=Genotype, y=Normalized_HBG)) + 
  geom_boxplot() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) 


## homo_LI
genotypes_homo_LI <- table_3rd[grep("homo_LI", table_3rd$Genotype), ]

table_homo_LI_mean_and_median <- setNames(data.frame(matrix(ncol = 11, nrow = 0)), 
                                          c("Genotype", "HBB_mean", "HBB_median",
                                            "HBD_mean", "HBD_median",
                                            "HBG_mean", "HBG_median",
                                            "alpha_mean", "alpha_median",
                                            "Count", "treatment"))

table_homo_LI_mean_and_median$Genotype <- as.character(table_homo_LI_mean_and_median$Genotype)
table_homo_LI_mean_and_median$treatment <- as.character(table_homo_LI_mean_and_median$treatment)
table_homo_LI_mean_and_median$HBB_mean <- as.double(table_homo_LI_mean_and_median$HBB_mean)
table_homo_LI_mean_and_median$HBB_median <- as.double(table_homo_LI_mean_and_median$HBB_median)
table_homo_LI_mean_and_median$HBD_mean <- as.double(table_homo_LI_mean_and_median$HBD_mean)
table_homo_LI_mean_and_median$HBD_median <- as.double(table_homo_LI_mean_and_median$HBD_median)
table_homo_LI_mean_and_median$HBG_mean <- as.double(table_homo_LI_mean_and_median$HBG_mean)
table_homo_LI_mean_and_median$HBG_median <- as.double(table_homo_LI_mean_and_median$HBG_median)
table_homo_LI_mean_and_median$alpha_mean <- as.double(table_homo_LI_mean_and_median$alpha_mean)
table_homo_LI_mean_and_median$alpha_median <- as.double(table_homo_LI_mean_and_median$alpha_median)

for (genotype in unique(genotypes_homo_LI$Genotype)){
  data_subset <- subset(table_3rd, subset = Genotype == genotype)
  if (nrow(data_subset) > 0) {
    HBB_mean_ <- mean(data_subset$HBB/data_subset$nCount_RNA)
    HBB_median_ <- median(data_subset$HBB/data_subset$nCount_RNA) 
    HBD_mean_ <- mean(data_subset$HBD/data_subset$nCount_RNA)
    HBD_median_ <- median(data_subset$HBD/data_subset$nCount_RNA)
    HBG_mean_ <- mean(data_subset$HBG/data_subset$nCount_RNA)
    HBG_median_ <- median(data_subset$HBG/data_subset$nCount_RNA)
    alpha_mean_ <- mean(data_subset$alpha/data_subset$nCount_RNA)
    alpha_median_ <- median(data_subset$alpha/data_subset$nCount_RNA)
    
    table_homo_LI_mean_and_median <- add_row(table_homo_LI_mean_and_median,Genotype = genotype, 
                                             HBB_mean = HBB_mean_, HBB_median = HBB_median_, 
                                             HBD_mean = HBD_mean_, HBD_median = HBD_median_, 
                                             HBG_mean = HBG_mean_, HBG_median = HBG_median_, 
                                             alpha_mean = alpha_mean_, alpha_median = alpha_median_, 
                                             Count = nrow(data_subset), treatment = data_subset$treatment[1]) 
    
  }
}

table_homo_LI_mean_and_median <- table_homo_LI_mean_and_median[order(table_homo_LI_mean_and_median$HBG_mean, decreasing = TRUE), ]

## HBB_mean and HBG_median correlation
ggplot(table_homo_LI_mean_and_median, aes(x=log(HBB_mean), y=log(HBG_mean))) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm) + 
  stat_poly_line() +
  stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n"))) +
  theme_bw()

######## HBG induction rate  ##########
# violin plot in UT 
table_subset <- subset(table_3rd, treatment == "UT" & Cell_type %in% cell_type)
table_subset$Cell_type <- factor(table_subset$Cell_type, levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE","Late-OrthoE", "EI-IE"))

ggplot(table_subset, aes(x = Cell_type, y = Normalized_HBG, color = Cell_type)) +
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  geom_hline(yintercept = 2) + 
  ylab("") +
  xlab("") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black", size = 12),
        axis.text.y = element_text(face ="bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
# PDF 4x 8 

# To determine HBG1 and HBG2 levels
## Normalized_HBG1 == 2
ggplot(subset(table_3rd, treatment == "UT"), aes(x = Cell_type, y = Normalized_HBG1)) +
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3)

## Normalized_HBG1 == 2
ggplot(subset(table_3rd, treatment == "UT"), aes(x = Cell_type, y = Normalized_HBG2)) +
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3)

cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE")

for (x in cell_type){
  
  print(x)

  results_HBG1_low <- table_3rd %>%
    filter(Cell_type == x) %>%
    filter(Normalized_HBG1 <= 2) %>%
    group_by(treatment) %>%
    tally()
    
  results_HBG1_high <- table_3rd %>%
    filter(Cell_type == x) %>%
    filter(Normalized_HBG1 > 2) %>%
    group_by(treatment) %>%
    tally()
  
  results_HBG2_low <- table_3rd %>%
    filter(Cell_type == x) %>%
    filter(Normalized_HBG2 <= 2) %>%
    group_by(treatment) %>%
    tally()
  
  results_HBG2_high <- table_3rd %>%
    filter(Cell_type == x) %>%
    filter(Normalized_HBG2 > 2) %>%
    group_by(treatment) %>%
    tally()
  
  results <- merge(x=results_HBG1_low,y=results_HBG1_high,by = "treatment" ,all= T)
  results <- merge(x=results,y=results_HBG2_low,by = "treatment" ,all= T)
  results <- merge(x=results,y=results_HBG2_high,by = "treatment" ,all= T)
  
  print(results)
  
}


for (x in cell_type){
  
  print(x)
  
  results_HBG_low <- table_3rd %>%
    filter(Cell_type == x) %>%
    filter(Normalized_HBG <= 2) %>%
    group_by(treatment) %>%
    tally()
  
  results_HBG_high <- table_3rd %>%
    filter(Cell_type == x) %>%
    filter(Normalized_HBG > 2) %>%
    group_by(treatment) %>%
    tally()

  results <- merge(x=results_HBG_low,y=results_HBG_high,by = "treatment" ,all= T)
  
  View(results)
  
}


#### HBG induction limitation
ggplot(table_3rd, aes(x=Genotype_group, y=Normalized_HBG)) + 
  geom_jitter() +
  geom_boxplot() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  facet_wrap(~Cell_type, 
             nrow = 2)


#### Average expression 

  geom_signif(comparisons = list(c("EI-IE", "Early-OrthoE")),
            map_signif_level=function(p) sprintf("***  p = %.2g", p),
            tip_length = 0) +
  geom_signif(comparisons = list(c("EI-IE","Mid-OrthoE")),
              map_signif_level=function(p) sprintf("***  p = %.2g", p),
              y_position = 9.3, tip_length = 0, vjust=0.4) +

    
    
############ EI-IE ##################    
data_subset <- subset(table_3rd, subset = Cell_type %in% c("EI-IE", "Early-OrthoE", "Mid-OrthoE"))
data_subset$Cell_type = with(data_subset, reorder(Cell_type, Normalized_HBB, median))

# compute one way anova
res.aov <- aov(Normalized_alpha ~ Cell_type, data = data_subset)
summary(res.aov)
TukeyHSD(res.aov)

EI_IE <- subset(data_subset, subset = Cell_type == "EI-IE")
EO <- subset(data_subset, subset = Cell_type == "Early-OrthoE")
MO <- subset(data_subset, subset = Cell_type == "Mid-OrthoE")

# Wilcoxon Rank-Sum Test
wilcox.test(EI_IE$Normalized_HBB, EO$Normalized_HBB, paired = FALSE, alternative = "two.sided") # p < 2.2e-16 
wilcox.test(EI_IE$Normalized_HBB, MO$Normalized_HBB, paired = FALSE, alternative = "two.sided") # p < 2.2e-16 
wilcox.test(EO$Normalized_HBB, MO$Normalized_HBB, paired = FALSE, alternative = "two.sided")

wilcox.test(EI_IE$Normalized_HBG, EO$Normalized_HBG, paired = FALSE, alternative = "two.sided") # p < 2.2e-16 
wilcox.test(EI_IE$Normalized_HBG, MO$Normalized_HBG, paired = FALSE, alternative = "two.sided")
wilcox.test(EO$Normalized_HBG, MO$Normalized_HBG, paired = FALSE, alternative = "two.sided") # p < 2.2e-16 

wilcox.test(EI_IE$Normalized_alpha, EO$Normalized_alpha, paired = FALSE, alternative = "two.sided")
wilcox.test(EI_IE$Normalized_alpha, MO$Normalized_alpha, paired = FALSE, alternative = "two.sided")

wilcox.test(EO$A2B_Ratio, MO$A2B_Ratio, paired = FALSE, alternative = "two.sided")


# Kruskal-Wallis Test
kruskal.test(Normalized_alpha ~ Cell_type ,data = data_subset)
conover.test(Normalized_alpha ~ Cell_type ,data = data_subset)


ggplot(data_subset, aes(x = Cell_type, y = Normalized_A2B_Ratio, fill = Cell_type)) +
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1) + 
  scale_fill_manual(values=c("#FC41C1", "#18B3B7", "#1395FF")) +
  #stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
  #             geom = "crossbar", width = 0.5, color = "#555555") + 
  geom_signif(comparisons = list(c("EI-IE", "Early-OrthoE")),
              map_signif_level = function(p) sprintf("***  p = %.2g", p),
              tip_length = 0, y_position = 5.5,          # lowest bracket
              test = "wilcox.test") +                     # match your test
  geom_signif(comparisons = list(c("EI-IE", "Mid-OrthoE")),
              map_signif_level = function(p) sprintf("***  p = %.2g", p),
              tip_length = 0, vjust = 0.4,
              y_position = 6.5,                           # ← was 9.3, now within ylim
              test = "wilcox.test") +
  geom_signif(comparisons = list(c("Early-OrthoE", "Mid-OrthoE")),
              map_signif_level = function(p) sprintf("***  p = %.2g", p),
              tip_length = 0, y_position = 7.5,           # highest bracket
              test = "wilcox.test") +
  ylim(0,10) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())



## TEST# ── Helper function: compute BH-adjusted p-values for 3 pairwise comparisons ──

compute_padj <- function(var1, var2, var3) {
  p_vals <- c(
    wilcox.test(var1, var2, paired = FALSE)$p.value,
    wilcox.test(var1, var3, paired = FALSE)$p.value,
    wilcox.test(var2, var3, paired = FALSE)$p.value
  )
  p_adj <- p.adjust(p_vals, method = "BH")
  names(p_adj) <- c("EI-IE vs Early-OrthoE", "EI-IE vs Mid-OrthoE", "Early-OrthoE vs Mid-OrthoE")
  print(p_adj)
  return(p_adj)
}

# ── Helper function: build boxplot with significance brackets ─────────────────

plot_signif <- function(data, y_var, y_label, y_lim, y_pos, p_adj) {
  ggplot(data, aes(x = Cell_type, y = .data[[y_var]], fill = Cell_type)) +
    geom_boxplot(color = "black", outlier.colour = "black") +
    scale_fill_manual(values = c("EI-IE" = "#FC41C1",
                                 "Early-OrthoE" = "#18B3B7",
                                 "Mid-OrthoE" = "#1395FF")) +
    geom_signif(comparisons = list(c("EI-IE", "Early-OrthoE")),
                annotations = sprintf("p = %.2g", p_adj[1]),
                tip_length  = 0, y_position = y_pos[1]) +
    geom_signif(comparisons = list(c("EI-IE", "Mid-OrthoE")),
                annotations = sprintf("p = %.2g", p_adj[2]),
                tip_length  = 0, y_position = y_pos[2], vjust = 0.4) +
    geom_signif(comparisons = list(c("Early-OrthoE", "Mid-OrthoE")),
                annotations = sprintf("p = %.2g", p_adj[3]),
                tip_length  = 0, y_position = y_pos[3]) +
    ylim(0, y_lim) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1,
                                 face = "bold", color = "black"),
      axis.text.y = element_text(face = "bold", color = "black"),
      panel.grid  = element_blank()
    ) +
    labs(x = NULL, y = y_label, title = y_label)
}

# ── Compute adjusted p-values for each variable ───────────────────────────────

cat("=== Normalized_HBB ===\n")
p_adj_HBB   <- compute_padj(EI_IE$Normalized_HBB,      EO$Normalized_HBB,      MO$Normalized_HBB)

cat("=== Normalized_HBG ===\n")
p_adj_HBG   <- compute_padj(EI_IE$Normalized_HBG,      EO$Normalized_HBG,      MO$Normalized_HBG)

cat("=== Normalized_alpha ===\n")
p_adj_alpha <- compute_padj(EI_IE$Normalized_alpha,     EO$Normalized_alpha,    MO$Normalized_alpha)

cat("=== Normalized_A2B_Ratio ===\n")
p_adj_A2B   <- compute_padj(EI_IE$Normalized_A2B_Ratio, EO$Normalized_A2B_Ratio, MO$Normalized_A2B_Ratio)

# ── Generate plots ────────────────────────────────────────────────────────────

p_HBB   <- plot_signif(data_subset, "Normalized_HBB",      "Normalized HBB (β-globin)",   y_lim = 8,  y_pos = c(5.5, 6.5, 7.5), p_adj = p_adj_HBB)
p_HBG   <- plot_signif(data_subset, "Normalized_HBG",      "Normalized HBG (γ-globin)",   y_lim = 8,  y_pos = c(5.5, 6.5, 7.5), p_adj = p_adj_HBG)
p_alpha <- plot_signif(data_subset, "Normalized_alpha",     "Normalized α-globin",         y_lim = 8,  y_pos = c(5.5, 6.5, 7.5), p_adj = p_adj_alpha)
p_A2B   <- plot_signif(data_subset, "Normalized_A2B_Ratio", "α/(β+δ+γ) Ratio",            y_lim = 8,  y_pos = c(5.5, 6.5, 7.5), p_adj = p_adj_A2B)

# ── Combine all plots ─────────────────────────────────────────────────────────

library(patchwork)
p_HBB | p_HBG | p_alpha | p_A2B

## TEST

## TEST2
# ── 1. Aggregate to pseudobulk (mean per treatment x Cell_type) ───────────────

pseudobulk <- data_subset %>%
  group_by(Cell_type, treatment) %>%          # treatment = biological replicate
  summarise(
    mean_HBB   = mean(Normalized_HBB,        na.rm = TRUE),
    mean_HBG   = mean(Normalized_HBG,        na.rm = TRUE),
    mean_alpha = mean(Normalized_alpha,       na.rm = TRUE),
    mean_A2B   = mean(Normalized_A2B_Ratio,  na.rm = TRUE),
    n_cells    = n(),                          # how many cells per group
    .groups    = "drop"
  ) %>%
  filter(n_cells >= 10)                        # exclude groups with too few cells

# ── Check pseudobulk ─────────────────────────────────────────────────────────
print(pseudobulk)
table(pseudobulk$Cell_type)                    # should show n = n_treatments per cell type

# ── 2. Split by cell type ─────────────────────────────────────────────────────

pb_EI_IE <- pseudobulk %>% filter(Cell_type == "EI-IE")
pb_EO    <- pseudobulk %>% filter(Cell_type == "Early-OrthoE")
pb_MO    <- pseudobulk %>% filter(Cell_type == "Mid-OrthoE")

# ── 3. Helper: compute BH-adjusted p-values ───────────────────────────────────

compute_padj <- function(var_EIIE, var_EO, var_MO) {
  p_vals <- c(
    wilcox.test(var_EIIE, var_EO, paired = FALSE)$p.value,
    wilcox.test(var_EIIE, var_MO, paired = FALSE)$p.value,
    wilcox.test(var_EO,   var_MO, paired = FALSE)$p.value
  )
  p_adj <- p.adjust(p_vals, method = "BH")
  names(p_adj) <- c("EI-IE vs Early-OrthoE",
                    "EI-IE vs Mid-OrthoE",
                    "Early-OrthoE vs Mid-OrthoE")
  print(p_adj)
  return(p_adj)
}

# ── 4. Compute adjusted p-values on pseudobulk ────────────────────────────────

cat("=== Normalized_HBB ===\n")
p_adj_HBB   <- compute_padj(pb_EI_IE$mean_HBB,   pb_EO$mean_HBB,   pb_MO$mean_HBB)

cat("=== Normalized_HBG ===\n")
p_adj_HBG   <- compute_padj(pb_EI_IE$mean_HBG,   pb_EO$mean_HBG,   pb_MO$mean_HBG)

cat("=== Normalized_alpha ===\n")
p_adj_alpha <- compute_padj(pb_EI_IE$mean_alpha,  pb_EO$mean_alpha,  pb_MO$mean_alpha)

cat("=== Normalized_A2B_Ratio ===\n")
p_adj_A2B   <- compute_padj(pb_EI_IE$mean_A2B,    pb_EO$mean_A2B,    pb_MO$mean_A2B)

# ── 5. Helper: build plot ─────────────────────────────────────────────────────

plot_signif <- function(data, y_var, y_label, y_lim, y_pos, p_adj) {
  ggplot(data, aes(x = Cell_type, y = .data[[y_var]], fill = Cell_type)) +
    geom_boxplot(color = "black", outlier.colour = "black") +
    geom_jitter(width = 0.1, size = 1.5, alpha = 0.6) +   # show pseudobulk points
    scale_fill_manual(values = c("EI-IE"        = "#FC41C1",
                                 "Early-OrthoE" = "#18B3B7",
                                 "Mid-OrthoE"   = "#1395FF")) +
    geom_signif(comparisons = list(c("EI-IE", "Early-OrthoE")),
                annotations = sprintf("p = %.2g", p_adj[1]),
                tip_length  = 0, y_position = y_pos[1]) +
    geom_signif(comparisons = list(c("EI-IE", "Mid-OrthoE")),
                annotations = sprintf("p = %.2g", p_adj[2]),
                tip_length  = 0, y_position = y_pos[2], vjust = 0.4) +
    geom_signif(comparisons = list(c("Early-OrthoE", "Mid-OrthoE")),
                annotations = sprintf("p = %.2g", p_adj[3]),
                tip_length  = 0, y_position = y_pos[3]) +
    ylim(0, y_lim) +
    theme_classic() +
    theme(
      axis.text.x  = element_text(angle = 45, vjust = 1, hjust = 1,
                                  face = "bold", color = "black"),
      axis.text.y  = element_text(face = "bold", color = "black"),
      panel.grid   = element_blank(),
      legend.position = "none"
    ) +
    labs(x = NULL, y = y_label,
         caption = paste0("Pseudobulk: n = ",
                          nrow(pb_EI_IE), " treatments per group"))
}

# ── 6. Generate plots on pseudobulk data ──────────────────────────────────────

p_HBB   <- plot_signif(pseudobulk, "mean_HBB",   "Normalized HBB (β-globin)", y_lim = 8, y_pos = c(5.0, 6.0, 7.0), p_adj = p_adj_HBB)
p_HBG   <- plot_signif(pseudobulk, "mean_HBG",   "Normalized HBG (γ-globin)", y_lim = 8, y_pos = c(5.0, 6.0, 7.0), p_adj = p_adj_HBG)
p_alpha <- plot_signif(pseudobulk, "mean_alpha",  "Normalized α-globin",       y_lim = 8, y_pos = c(5.0, 6.0, 7.0), p_adj = p_adj_alpha)
p_A2B   <- plot_signif(pseudobulk, "mean_A2B",    "α/(β+δ+γ) Ratio",          y_lim = 8, y_pos = c(5.0, 6.0, 7.0), p_adj = p_adj_A2B)

# ── 7. Combine ────────────────────────────────────────────────────────────────

library(patchwork)
p_HBB | p_HBG | p_alpha | p_A2B
## TEST2


## TEST3 

library(ggsignif)
library(patchwork)

# ── 1. Aggregate to pseudobulk (exclude UT) ───────────────────────────────────

pseudobulk <- data_subset %>%
  filter(treatment != "UT") %>%
  group_by(Cell_type, treatment) %>%
  summarise(
    mean_HBB   = mean(Normalized_HBB,    na.rm = TRUE),
    mean_HBG   = mean(Normalized_HBG,    na.rm = TRUE),
    mean_alpha = mean(Normalized_alpha,   na.rm = TRUE),
    mean_A2B   = mean(A2B_Ratio,          na.rm = TRUE),  # ← fixed
    n_cells    = n(),
    .groups    = "drop"
  ) %>%
  filter(n_cells >= 10) %>%
  filter(!is.na(mean_HBB), !is.na(mean_HBG),
         !is.na(mean_alpha), !is.na(mean_A2B))

# ── Check ─────────────────────────────────────────────────────────────────────

print(pseudobulk)
table(pseudobulk$Cell_type, pseudobulk$treatment)

pb_EI_IE <- pseudobulk %>% filter(Cell_type == "EI-IE")
pb_EO    <- pseudobulk %>% filter(Cell_type == "Early-OrthoE")
pb_MO    <- pseudobulk %>% filter(Cell_type == "Mid-OrthoE")

cat("EI-IE n =", nrow(pb_EI_IE), "\n")
cat("EO n =",    nrow(pb_EO),    "\n")
cat("MO n =",    nrow(pb_MO),    "\n")

# ── 2. Safe t-test wrapper ────────────────────────────────────────────────────

safe_ttest <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]
  
  if (length(x) < 2 || length(y) < 2) {
    warning("Too few observations, returning NA")
    return(NA)
  }
  
  sd_x <- sd(x)
  sd_y <- sd(y)
  
  if (isTRUE(is.na(sd_x)) || isTRUE(is.na(sd_y))) {
    warning("SD is NA, returning NA")
    return(NA)
  }
  
  if (isTRUE(sd_x == 0) || isTRUE(sd_y == 0)) {
    warning("Constant values detected, returning NA")
    return(NA)
  }
  
  t.test(x, y, paired = FALSE)$p.value
}

# ── 3. Helper: compute BH-adjusted p-values ───────────────────────────────────

compute_padj <- function(var_EIIE, var_EO, var_MO) {
  p_vals <- c(
    safe_ttest(var_EIIE, var_EO),
    safe_ttest(var_EIIE, var_MO),
    safe_ttest(var_EO,   var_MO)
  )
  
  cat("Raw p-values:", p_vals, "\n")
  
  p_adj        <- rep(NA, 3)
  valid        <- !is.na(p_vals)
  p_adj[valid] <- p.adjust(p_vals[valid], method = "BH")
  
  names(p_adj) <- c("EI-IE vs Early-OrthoE",
                    "EI-IE vs Mid-OrthoE",
                    "Early-OrthoE vs Mid-OrthoE")
  print(p_adj)
  return(p_adj)
}

# ── 4. Compute adjusted p-values ──────────────────────────────────────────────

cat("=== Normalized_HBB ===\n")
p_adj_HBB   <- compute_padj(pb_EI_IE$mean_HBB,   pb_EO$mean_HBB,   pb_MO$mean_HBB)

cat("=== Normalized_HBG ===\n")
p_adj_HBG   <- compute_padj(pb_EI_IE$mean_HBG,   pb_EO$mean_HBG,   pb_MO$mean_HBG)

cat("=== Normalized_alpha ===\n")
p_adj_alpha <- compute_padj(pb_EI_IE$mean_alpha,  pb_EO$mean_alpha,  pb_MO$mean_alpha)

cat("=== A2B_Ratio ===\n")
p_adj_A2B   <- compute_padj(pb_EI_IE$mean_A2B,    pb_EO$mean_A2B,    pb_MO$mean_A2B)

# ── 5. Helper: build plot ─────────────────────────────────────────────────────

plot_signif <- function(data, y_var, y_label, y_lim, y_pos, p_adj) {
  
  anno <- sapply(p_adj, function(p) {
    if (is.na(p)) return("NA")
    sprintf("p = %.2g", p)
  })
  
  ggplot(data, aes(x = Cell_type, y = .data[[y_var]], fill = Cell_type)) +
    geom_boxplot(color = "black", outlier.colour = "black") +
    geom_jitter(width = 0.1, size = 2, alpha = 0.7) +
    scale_fill_manual(values = c("EI-IE"        = "#FC41C1",
                                 "Early-OrthoE" = "#18B3B7",
                                 "Mid-OrthoE"   = "#1395FF")) +
    geom_signif(comparisons = list(c("EI-IE", "Early-OrthoE")),
                annotations = anno[1],
                tip_length  = 0,
                y_position  = y_pos[1]) +
    geom_signif(comparisons = list(c("EI-IE", "Mid-OrthoE")),
                annotations = anno[2],
                tip_length  = 0,
                y_position  = y_pos[2],
                vjust       = 0.4) +
    geom_signif(comparisons = list(c("Early-OrthoE", "Mid-OrthoE")),
                annotations = anno[3],
                tip_length  = 0,
                y_position  = y_pos[3]) +
    ylim(0, y_lim) +
    theme_classic() +
    theme(
      axis.text.x     = element_text(angle = 45, vjust = 1, hjust = 1,
                                     face = "bold", color = "black"),
      axis.text.y     = element_text(face = "bold", color = "black"),
      panel.grid      = element_blank(),
      legend.position = "none"
    ) +
    labs(x       = NULL,
         y       = y_label,
         caption = paste0("Pseudobulk t-test, BH correction, n = ",
                          nrow(pb_EI_IE), " treatments (UT excluded)"))
}

# ── 6. Generate plots ─────────────────────────────────────────────────────────

p_HBB   <- plot_signif(pseudobulk, "mean_HBB",
                       "Normalized HBB (β-globin)",
                       y_lim = 8, y_pos = c(5.0, 6.0, 7.0),
                       p_adj = p_adj_HBB)

p_HBG   <- plot_signif(pseudobulk, "mean_HBG",
                       "Normalized HBG (γ-globin)",
                       y_lim = 8, y_pos = c(5.0, 6.0, 7.0),
                       p_adj = p_adj_HBG)

p_alpha <- plot_signif(pseudobulk, "mean_alpha",
                       "Normalized α-globin",
                       y_lim = 8, y_pos = c(5.0, 6.0, 7.0),
                       p_adj = p_adj_alpha)

p_A2B   <- plot_signif(pseudobulk, "mean_A2B",
                       "α/(β+δ+γ) Ratio",
                       y_lim = 8, y_pos = c(5.0, 6.0, 7.0),
                       p_adj = p_adj_A2B)

# ── 7. Combine ────────────────────────────────────────────────────────────────

p_HBB | p_HBG | p_alpha | p_A2B
## TEST3

# ── Plot function matching your style ─────────────────────────────────────────

plot_pseudobulk <- function(data, y_var, y_label, y_lim, y_pos, p_adj) {
  
  anno <- sapply(p_adj, function(p) {
    if (is.na(p)) return("NA")
    sprintf("p = %.2g", p)
  })
  
  ggplot(data, aes(x = Cell_type, y = log10(.data[[y_var]]), fill = Cell_type)) +
    geom_boxplot(color = "black", outlier.colour = "black", notchwidth = 1) +
    geom_jitter(width = 0.1, size = 2, alpha = 0.7) +
    scale_fill_manual(values = c("EI-IE"        = "#FC41C1",
                                 "Early-OrthoE" = "#18B3B7",
                                 "Mid-OrthoE"   = "#1395FF")) +
  #  geom_signif(comparisons = list(c("EI-IE", "Early-OrthoE")),
   #             annotations = anno[1],
    #            tip_length  = 0, y_position = y_pos[1]) +
    #geom_signif(comparisons = list(c("EI-IE", "Mid-OrthoE")),
    #            annotations = anno[2],
    #            tip_length  = 0, y_position = y_pos[2], vjust = 0.4) +
    #geom_signif(comparisons = list(c("Early-OrthoE", "Mid-OrthoE")),
    #            annotations = anno[3],
    #            tip_length  = 0, y_position = y_pos[3]) +
    ylim(-1, 1) +
    theme_bw() +
    theme(
      axis.text.x      = element_text(angle = 45, vjust = 1, hjust = 1,
                                      face = "bold", color = "black", size = 12),
      axis.text.y      = element_text(face = "bold", color = "black", size = 12),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position  = "none"
    ) +
    labs(x       = NULL,
         y       = y_label,
         caption = paste0("Pseudobulk t-test, BH correction, n = ",
                          nrow(pb_EI_IE), " treatments (UT excluded)"))
}

# ── Generate individual plots ─────────────────────────────────────────────────

p_HBB   <- plot_pseudobulk(pseudobulk, "mean_HBB",
                             "Normalized HBB (β-globin)",
                             y_lim = 8, y_pos = c(5.0, 6.0, 7.0),
                             p_adj = p_adj_HBB)


p_HBG   <- plot_pseudobulk(pseudobulk, "mean_HBG",
                             "Normalized HBG (γ-globin)",
                             y_lim = 8, y_pos = c(5.0, 6.0, 7.0),
                             p_adj = p_adj_HBG)

p_alpha <- plot_pseudobulk(pseudobulk, "mean_alpha",
                             "Normalized α-globin",
                             y_lim = 8, y_pos = c(5.0, 6.0, 7.0),
                             p_adj = p_adj_alpha)

p_A2B   <- plot_pseudobulk(pseudobulk, "mean_A2B",
                             "α/(β+δ+γ) Ratio",
                             y_lim = 10, y_pos = c(5.0, 6.0, 7.0),
                             p_adj = p_adj_A2B)

ggplot(pseudobulk, aes(x = Cell_type, y = mean_A2B, fill = Cell_type)) +
  geom_boxplot(color = "black", outlier.colour = "black", notchwidth = 1) +
  geom_jitter(width = 0.1, size = 2, alpha = 0.7) +
  scale_fill_manual(values = c("EI-IE"        = "#FC41C1",
                               "Early-OrthoE" = "#18B3B7",
                               "Mid-OrthoE"   = "#1395FF")) +
  scale_y_log10(
    breaks = c(0.01, 0.1, 1, 10, 100),      # ← normal numbers
    labels = c("0.01", "0.1", "1", "10", "100")  # ← show as normal numbers
  ) +
  annotation_logticks(sides = "l") +
  theme_bw() +
  theme(
    axis.text.x      = element_text(angle = 45, vjust = 1, hjust = 1,
                                    face = "bold", color = "black", size = 12),
    axis.text.y      = element_text(face = "bold", color = "black", size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position  = "none"
  ) +
  labs(x       = NULL,
       y       = " (log10 scale)",
       caption = paste0("Pseudobulk t-test, BH correction, n = ",
                        nrow(pb_EI_IE), " treatments (UT excluded)"))


# ── Print individually ────────────────────────────────────────────────────────

print(p_HBB)
print(p_HBG)
print(p_alpha)
print(p_A2B)

# ── Or combine ────────────────────────────────────────────────────────────────

p_HBB | p_HBG | p_alpha | p_A2B



## Bar plot
# ── Plot function: bar plot style ─────────────────────────────────────────────

plot_pseudobulk_bar <- function(data, y_var, y_label, y_lim, y_pos, p_adj) {
  
  anno <- sapply(p_adj, function(p) {
    if (is.na(p)) return("NA")
    sprintf("p = %.2g", p)
  })
  
  # compute mean and se for error bars
  data_summary <- data %>%
    group_by(Cell_type) %>%
    summarise(
      mean_val = mean(.data[[y_var]], na.rm = TRUE),
      se_val   = sd(.data[[y_var]], na.rm = TRUE) / sqrt(n()),
      .groups  = "drop"
    ) %>%
    mutate(Cell_type = factor(Cell_type, levels = c("EI-IE", "Early-OrthoE", "Mid-OrthoE")))
  
  ggplot(data_summary, aes(x = Cell_type, y = mean_val, fill = Cell_type)) +
    geom_bar(stat     = "identity",
             color    = "black",
             width    = 0.6) +
    geom_errorbar(aes(ymin = mean_val - se_val,
                      ymax = mean_val + se_val),
                  width     = 0.2,
                  linewidth = 0.6) +
    #geom_jitter(data  = data,                             # overlay individual points
    #            aes(x = Cell_type,
    #                y = .data[[y_var]]),
    #            width = 0.1, size = 2,
    #            alpha = 0.7, inherit.aes = FALSE) +
    scale_fill_manual(values = c("EI-IE"        = "#FC41C1",
                                 "Early-OrthoE" = "#18B3B7",
                                 "Mid-OrthoE"   = "#1395FF")) +
    #geom_signif(comparisons = list(c("EI-IE", "Early-OrthoE")),
    #            annotations = anno[1],
    #            tip_length  = 0, y_position = y_pos[1]) +
    #geom_signif(comparisons = list(c("EI-IE", "Mid-OrthoE")),
    #            annotations = anno[2],
    #            tip_length  = 0, y_position = y_pos[2], vjust = 0.4) +
    #geom_signif(comparisons = list(c("Early-OrthoE", "Mid-OrthoE")),
    #            annotations = anno[3],
    #            tip_length  = 0, y_position = y_pos[3]) +
    scale_y_continuous(limits = c(0, y_lim), expand = c(0, 0)) +
    theme_bw() +
    theme(
      axis.text.x      = element_text(angle = 45, vjust = 1, hjust = 1,
                                      face = "bold", color = "black", size = 12),
      axis.text.y      = element_text(face = "bold", color = "black", size = 12),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position  = "none"
    ) +
    labs(x       = NULL,
         y       = y_label,
         caption = paste0("Pseudobulk t-test, BH correction, n = ",
                          nrow(pb_EI_IE), " treatments (UT excluded)"))
}

# ── Generate individual plots ─────────────────────────────────────────────────

p_HBB   <- plot_pseudobulk_bar(pseudobulk, "mean_HBB",
                               "Normalized HBB (β-globin)",
                               y_lim = 10, y_pos = c(5.0, 6.0, 7.0),
                               p_adj = p_adj_HBB)

p_HBG   <- plot_pseudobulk_bar(pseudobulk, "mean_HBG",
                               "Normalized HBG (γ-globin)",
                               y_lim = 10, y_pos = c(5.0, 6.0, 7.0),
                               p_adj = p_adj_HBG)

p_alpha <- plot_pseudobulk_bar(pseudobulk, "mean_alpha",
                               "Normalized α-globin",
                               y_lim = 10, y_pos = c(5.0, 6.0, 7.0),
                               p_adj = p_adj_alpha)

p_A2B   <- plot_pseudobulk_bar(pseudobulk, "mean_A2B",
                               "α/(β+δ+γ) Ratio",
                               y_lim = 8, y_pos = c(5.0, 6.0, 7.0),
                               p_adj = p_adj_A2B)

# ── Print individually ────────────────────────────────────────────────────────

print(p_HBB)
print(p_HBG)
print(p_alpha)
print(p_A2B)

# ── Or combine ────────────────────────────────────────────────────────────────

p_HBB | p_HBG | p_alpha | p_A2B









ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/C11/boxplot_alpha.pdf',
       dpi = 300,
       device = 'pdf',
       width = 1200,
       height = 1200,
       units = 'px')

data_subset <- data_subset %>%
  filter(A2B_Ratio != Inf)

temp <- data_subset %>%
  filter(Cell_type == "Mid-OrthoE")
log(median(temp$A2B_Ratio))

temp <- data_subset %>%
  group_by(Cell_type) %>%
  summarise(median_HBB = median(Normalized_HBB), median_HBD = median(Normalized_HBD), median_HBG = median(Normalized_HBG), median_alpha = median(Normalized_alpha), median_a2BG =  median(A2bg_Ratio))
  

# median alpha/BDG 0.9071567, 0.3398548, 0.3637192
# median log10 -0.097, -1.079, -1.011
# mean alpha/BDG 1.683406-0.2262, 0.4364051, 0.5850747

ggplot(data_subset, aes(x = Cell_type, y = A2B_Ratio, fill = Cell_type)) +
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1) + 
  scale_fill_manual(values=c("#FC41C1", "#18B3B7", "#1395FF")) +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100), labels = c(0.01, 0.1, 1, 10, 100)) +
  #stat_summary(fun.y = mean, geom="point",colour="darkred", size=3) +
  #stat_summary(fun.data = mean, geom="text", vjust=-0.7) + 
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black", size = 12),
        axis.text.y = element_text(face ="bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


ggplot(data_subset, aes(x = Cell_type, y = Normalized_HBD, fill = Cell_type)) +
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1) + 
  scale_fill_manual(values=c("#FC41C1", "#18B3B7", "#1395FF")) +
  #stat_summary(fun.y = mean, geom="point",colour="darkred", size=3) +
  #stat_summary(fun.data = mean, geom="text", vjust=-0.7) + 
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black", size = 12),
        axis.text.y = element_text(face ="bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggplot(data_subset, aes(x = Cell_type, y = A2bg_Ratio, fill = Cell_type)) +
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1) + 
  scale_fill_manual(values=c("#FC41C1", "#18B3B7", "#1395FF")) +
  #stat_summary(fun.y = mean, geom="point",colour="darkred", size=3) +
  #stat_summary(fun.data = mean, geom="text", vjust=-0.7) + 
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100), labels = c(0.01, 0.1, 1, 10, 100)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black", size = 12),
        axis.text.y = element_text(face ="bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggsave(file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/C11/20241111_boxplot_a2bg.pdf',
       dpi = 300,
       device = 'pdf',
       width = 1200,
       height = 1200,
       units = 'px')
############### HDR/SI_In & SI_In/SI_In ################
# Find a specific group that maintaining similar beta/alpha ratio and increase HBG ratio

HBG_low <- subset(table_3rd, subset = seurat_clusters == "12")
HBG_low <- subset(HBG_low, subset = (Genotype_group %in% c("SI_In/SI_In","HDR/SI_In","homo_SCD_UT")))

HBG_low$Genotype = with(HBG_low, reorder(Genotype, Normalized_HBG, nmedian))

ggplot(HBG_low, aes(x = Genotype, y = Normalized_HBG)) +
  geom_boxplot() +
  geom_jitter() +
  #ylim(8.4, 9.2) +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) 



########### PTC ###########
PTC1_1 <- table_3rd %>% # NS19
  filter(grepl("homo_SI_Out-1_", Genotype, ignore.case = TRUE)) 

PTC1_10 <- table_3rd %>% # NS16
  filter(grepl("homo_SI_Out-10_", Genotype, ignore.case = TRUE))

PTC1_19 <- table_3rd %>% # N13
  filter(grepl("homo_SI_Out-19_", Genotype, ignore.case = TRUE))

PTC1_26 <- table_3rd %>% # NS14
  filter(grepl("homo_SI_Out-26_", Genotype, ignore.case = TRUE))

PTC1_13 <- table_3rd %>% # NS15
  filter(grepl("homo_SI_Out-13_", Genotype, ignore.case = TRUE))



PTC2_1 <- table_3rd %>% # NS23
  filter(grepl("homo_SI_Out\\+1_", Genotype, ignore.case = TRUE))

PTC2_2 <- table_3rd %>% # N22
  filter(grepl("homo_SI_Out-2_", Genotype, ignore.case = TRUE))

PTC2_5 <- table_3rd %>% # NS21
  filter(grepl("homo_SI_Out-5_", Genotype, ignore.case = TRUE))

PTC2_8 <- table_3rd %>% # NS20
  filter(grepl("homo_SI_Out-8_", Genotype, ignore.case = TRUE))

PTC2_2_2 <- table_3rd %>% # 
  filter(grepl("homo_SI_Out\\+2_", Genotype, ignore.case = TRUE))

PCT1_list = list(PTC1_1, PTC1_10, PTC1_19, PTC1_26, PTC1_13)
PCT2_list = list(PTC2_1, PTC2_2, PTC2_5, PTC2_8,PTC2_2_2)

for (x in PCT1_list){
  HBB_mean <- mean(x$Normalized_HBB)
  print(HBB_mean)
}

for (x in PCT2_list){
  HBB_mean <- mean(x$Normalized_HBB)
  print(HBB_mean)
}

PTC_group_1 <- c("homo_SI_Out-1 (NS18)", "homo_SI_Out-26 (NS13)", "homo_SI_Out-19 (NS12)", "homo_SI_Out-10 (NS15)")
PTC_group_2 <- c("homo_SI_Out+1 (NS22)", "homo_SI_Out-2 (NS21)", "homo_SI_Out-5 (NS20)", "homo_SI_Out-8 (NS19)")

table_3rd_PTC <- table_3rd %>% 
  mutate(PTC = case_when(grepl("homo_SI_Out-1_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-1 (NS18)",
                         grepl("homo_SI_Out-10_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-10 (NS15)",
                         grepl("homo_SI_Out-19_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-19 (NS12)",
                         grepl("homo_SI_Out-26_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-26 (NS13)",
                         grepl("homo_SI_Out\\+1_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out+1 (NS22)",
                        # grepl("homo_SI_Out-13_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-13 (NS14)",
                         grepl("homo_SI_Out-2_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-2 (NS21)",
                         grepl("homo_SI_Out-5_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-5 (NS20)",
                         grepl("homo_SI_Out-8_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-8 (NS19)",
                         grepl("homo_SCD_UT", Genotype, ignore.case = TRUE) ~ "homo_SCD_UT",
                         grepl("HBB-null", Genotype_group, ignore.case = TRUE) ~ "HBB-null",
                        
                         )) %>%
  drop_na(PTC) %>%
  mutate(PTC_group = case_when(PTC %in% PTC_group_1 ~ "PTC_group_1",
                               PTC %in% PTC_group_2 ~ "PTC_group_2",
                               PTC == "homo_SCD_UT" ~ "homo_SCD_UT",
                               PTC == "HBB-null" ~ "HBB-null"))

table_3rd_PTC$PTC = with(table_3rd_PTC, reorder(PTC, Normalized_HBB, nmean))
ggplot(table_3rd_PTC, aes(x = PTC, y = Normalized_beta, fill = PTC)) +
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1,na.rm = TRUE) + 
  scale_fill_manual(values=c("#00A087",
                             "#E64B35","#E64B35","#E64B35","#E64B35",
                             "#3C5488","#3C5488","#3C5488","#3C5488","#DBDBDB"
                             
                             
  )) +
  ylim(3.5,8.5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill=NA,colour = "black", size=1))

## pesudobulk 
library(rstatix)
library(ggpubr)

# ── 1. Pseudobulk aggregation per PTC_group x treatment ───────────────────────

pseudobulk_PTC <- table_3rd_PTC %>%
  filter(PTC_group %in% c("homo_SCD_UT", "PTC_group_1", "PTC_group_2")) %>%
  #filter(treatment != "UT") %>%
  group_by(PTC_group, treatment) %>%
  summarise(
    mean_HBB = mean(Normalized_HBB, na.rm = TRUE),
    n_cells  = n(),
    .groups  = "drop"
  ) %>%
  filter(n_cells >= 10)

cat("Pseudobulk summary:\n")
print(pseudobulk_PTC)
table(pseudobulk_PTC$PTC_group, pseudobulk_PTC$treatment)

# ── 2. Safe t-test ────────────────────────────────────────────────────────────

safe_ttest <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]
  if (length(x) < 2 || length(y) < 2) return(NA)
  sd_x <- sd(x); sd_y <- sd(y)
  if (isTRUE(is.na(sd_x)) || isTRUE(is.na(sd_y))) return(NA)
  if (isTRUE(sd_x == 0)   || isTRUE(sd_y == 0))   return(NA)
  t.test(x, y, paired = FALSE)$p.value
}

# ── 3. Extract per group ──────────────────────────────────────────────────────

pb_UT  <- pseudobulk_PTC %>% filter(PTC_group == "homo_SCD_UT")
pb_G1  <- pseudobulk_PTC %>% filter(PTC_group == "PTC_group_1")
pb_G2  <- pseudobulk_PTC %>% filter(PTC_group == "PTC_group_2")

# ── 4. Compute raw p-values ───────────────────────────────────────────────────

p_vals <- c(
  "homo_SCD_UT vs PTC_group_1" = safe_ttest(pb_UT$mean_HBB, pb_G1$mean_HBB),
  "homo_SCD_UT vs PTC_group_2" = safe_ttest(pb_UT$mean_HBB, pb_G2$mean_HBB),
  "PTC_group_1 vs PTC_group_2" = safe_ttest(pb_G1$mean_HBB, pb_G2$mean_HBB)
)

cat("\nRaw p-values:\n")
print(p_vals)

# ── 5. BH adjustment ─────────────────────────────────────────────────────────

valid      <- !is.na(p_vals)
p_adj      <- rep(NA_real_, length(p_vals))
names(p_adj) <- names(p_vals)
p_adj[valid] <- p.adjust(p_vals[valid], method = "BH")

cat("\nBH-adjusted p-values:\n")
print(p_adj)

# ── 6. Summary table ─────────────────────────────────────────────────────────

results <- data.frame(
  comparison   = names(p_vals),
  p_raw        = p_vals,
  p_adj_BH     = p_adj,
  significance = case_when(
    p_adj < 0.001 ~ "***",
    p_adj < 0.01  ~ "**",
    p_adj < 0.05  ~ "*",
    TRUE          ~ "ns"
  )
)

cat("\nFull results:\n")
print(results)

# ── 7. Plot with significance ─────────────────────────────────────────────────

# build annotation dataframe
anno_df <- results %>%
  filter(significance != "ns") %>%
  mutate(
    group1     = gsub(" vs .*", "", comparison),
    group2     = gsub(".* vs ", "", comparison),
    y.position = c(7.5, 8.0, 8.5)[seq_len(nrow(.))]   # stacked brackets
  )

ggplot(table_3rd_PTC %>%
         filter(PTC_group %in% c("homo_SCD_UT", "PTC_group_1", "PTC_group_2")),
       aes(x = PTC_group, y = Normalized_HBB, fill = PTC_group)) +
  geom_boxplot(color          = "black",
               outlier.colour = "black",
               notchwidth     = 1,
               na.rm          = TRUE) +
  scale_fill_manual(values = c("homo_SCD_UT" = "#DBDBDB",
                               "PTC_group_1" = "#E64B35",
                               "PTC_group_2" = "#3C5488")) +
  {if (nrow(anno_df) > 0)
    geom_signif(data        = anno_df,
                aes(xmin    = group1,
                    xmax    = group2,
                    annotations = significance,
                    y_position  = y.position),
                manual      = TRUE,
                tip_length  = 0.01,
                inherit.aes = FALSE)
  } +
  ylim(3.5, 15) +
  theme_bw() +
  theme(
    axis.text.x      = element_text(angle = 45, vjust = 1, hjust = 1,
                                    face = "bold", color = "black"),
    axis.text.y      = element_text(face = "bold", color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position  = "none"
  ) +
  labs(x       = NULL,
       y       = "Normalized HBB",
       title   = "HBB Expression: homo_SCD_UT vs PTC Groups",
       caption = "Pseudobulk t-test, BH correction (UT excluded)")

# PDF 4 x 7

ggplot(table_3rd_PTC, aes(x = PTC, y = Normalized_A2B_Ratio, fill = PTC)) +
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1,na.rm = TRUE) + 
  scale_fill_manual(values=c("#00A087",
                             "#E64B35","#E64B35","#E64B35","#E64B35",
                             "#3C5488","#3C5488","#3C5488","#3C5488","#DBDBDB"
                             
                             
  )) +
  ylim(-5,5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill=NA,colour = "black", size=1))



## Hetero PTCs
table_genotype_PTC <- read.csv(file = "/Users/mingmingcao/Desktop/Desktop\ -\ Mingming’s\ MacBook\ Pro/scRNAseq/scHBB/scHBB/3rd/Genotyping/Results/20240425_cat_genotype_PTC.csv", header = TRUE)

table_genotype_PTC <- table_genotype_PTC %>% 
  mutate(Allele_ratio = case_when(grepl("SI_Out-1_", Allele_1, ignore.case = TRUE) ~ Count_1/(Count_1+Count_2),
                         grepl("SI_Out-10_", Allele_1, ignore.case = TRUE) ~ Count_1/(Count_1+Count_2),
                         grepl("SI_Out-19_", Allele_1, ignore.case = TRUE) ~ Count_1/(Count_1+Count_2),
                         grepl("SI_Out-26_", Allele_1, ignore.case = TRUE) ~ Count_1/(Count_1+Count_2),
                         grepl("SI_Out\\+1_", Allele_1, ignore.case = TRUE) ~ Count_2/(Count_1+Count_2),
                         grepl("SI_Out-2_", Allele_1, ignore.case = TRUE) ~ Count_2/(Count_1+Count_2),
                         grepl("SI_Out-5_", Allele_1, ignore.case = TRUE) ~ Count_2/(Count_1+Count_2),
                         grepl("SI_Out-8_", Allele_1, ignore.case = TRUE) ~ Count_2/(Count_1+Count_2)
  )) %>%
  drop_na(Allele_ratio)

table_genotype_PTC <- table_genotype_PTC %>% 
  mutate(allele1 = case_when(grepl("SI_Out-1_", Allele_1, ignore.case = TRUE) ~ "SI_Out-1",
                                  grepl("SI_Out-10_", Allele_1, ignore.case = TRUE) ~ "SI_Out-10",
                                  grepl("SI_Out-19_", Allele_1, ignore.case = TRUE) ~ "SI_Out-19",
                                  grepl("SI_Out-26_", Allele_1, ignore.case = TRUE) ~ "SI_Out-26",
                             grepl("SI_Out-1_", Allele_2, ignore.case = TRUE) ~ "SI_Out-1",
                             grepl("SI_Out-10_", Allele_2, ignore.case = TRUE) ~ "SI_Out-10",
                             grepl("SI_Out-19_", Allele_2, ignore.case = TRUE) ~ "SI_Out-19",
                             grepl("SI_Out-26_", Allele_2, ignore.case = TRUE) ~ "SI_Out-26")) %>%
  drop_na(allele1) %>%
  mutate(allele2 = case_when(grepl("SI_Out\\+1_", Allele_1, ignore.case = TRUE) ~ "SI_Out+1",
                                   grepl("SI_Out-2_", Allele_1, ignore.case = TRUE) ~ "SI_Out-2",
                                   grepl("SI_Out-5_", Allele_1, ignore.case = TRUE) ~ "SI_Out-5",
                                   grepl("SI_Out-8_", Allele_1, ignore.case = TRUE) ~ "SI_Out-8",
                             grepl("SI_Out\\+1_", Allele_2, ignore.case = TRUE) ~ "SI_Out+1",
                             grepl("SI_Out-2_", Allele_2, ignore.case = TRUE) ~ "SI_Out-2",
                             grepl("SI_Out-5_", Allele_2, ignore.case = TRUE) ~ "SI_Out-5",
                             grepl("SI_Out-8_", Allele_2, ignore.case = TRUE) ~ "SI_Out-8")) %>%
  drop_na(allele2) %>%
  mutate(Allele = paste(allele1, allele2, sep = "/")) %>%
  filter()

table_genotype_PTC$Allele = with(table_genotype_PTC, reorder(Allele, Allele_ratio, nmedian))

ggplot(table_genotype_PTC, aes(x = Allele, y = Allele_ratio, fill = Allele)) +
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1,na.rm = TRUE, show.legend = FALSE) + 
  scale_fill_manual(values = c("#DBDBDB","#DBDBDB","#DBDBDB","#DBDBDB",
                      "#DBDBDB","#DBDBDB","#DBDBDB","#DBDBDB",
                      "#DBDBDB","#DBDBDB","#DBDBDB","#DBDBDB",
                      "#DBDBDB","#DBDBDB","#DBDBDB","#DBDBDB")) +
  
  #geom_jitter(height = 0, width = 0.25, size = 0.3) +
  ylim(0,1) +
  ylab("") +
  xlab("") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black", size = 10),
        axis.text.y = element_text(face ="bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill=NA,colour = "black", size=1))

################## Genotype composition ###############
### altered 1 
  

counts <- table_all_genotype %>%
  group_by(Day, orig.ident, Cell_type) %>%
  count()

m1<- table_all_genotype %>%
  filter(Genotype_group == "NULL/NULL") %>%
  group_by(treatment) %>%
  count()

m2<- table_all_genotype %>%
  group_by(treatment) %>%
  count()


table_all_genotype %>%
  filter(Genotype_group == "NULL/NULL") %>%
  group_by(treatment,Day) %>%
  count()

#table_all_genotype <- table_all_genotype

  
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")
#genotypes_more_than_100 <- c("HBD/SI_In","SCD/SI_In","HDR/SCD","HDR/HBD","HDR/SI_In",
#                  "SI_In/SI_In","homo_HDR","homo_SCD",
#                  "homo_HBD","HBD/SI_Out","homo_SI_In","HDR/SI_Out",
#                  "SI_In/LD","SCD/SI_Out","SI_In/SI_Out","HDR/LD",
#                  "SI_Out/SI_Out","SI_Out/LD","SI_Out/LI","homo_LD",
#                  "homo_SI_Out","HBB-null")

# R-66S RNP
table_all_genotype_R66SRNP <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R66S-RNP") %>%
  filter(Cell_type %in% cell_type)
  
table_all_genotype_R66SRNP_ <- table_all_genotype_R66SRNP %>%
  group_by(Cell_type, Genotype_group) %>%
  #filter(Genotype_group %in% genotypes_more_than_100) %>%
  count()

table_all_genotype_R66SRNP %>%
  #filter(Genotype_group %in% genotypes_more_than_100) %>%
  group_by(Cell_type) %>%
  count()

table_all_genotype_R66SRNP_ <- table_all_genotype_R66SRNP_ %>%
  mutate(perc = case_when(Cell_type == "EI-IE" ~ n*100/714,
                          Cell_type == "BasoE" ~ n*100/2366,
                          Cell_type == "Early-OrthoE" ~ n*100/733,
                          Cell_type == "Early-PolyE" ~ n*100/3698,
                          Cell_type == "Late-OrthoE" ~ n*100/437,
                          Cell_type == "Late-PolyE" ~ n*100/793,
                          Cell_type == "Mid-OrthoE" ~ n*100/3444,
                          Cell_type == "ProE" ~ n*100/1359,
  )) %>%
  arrange(match(Cell_type, cell_type)) %>%
  mutate(Cell_type = factor(Cell_type, levels=cell_type))

table_all_genotype_R66SRNP_ <- table_all_genotype_R66SRNP_ %>%
  mutate(Order = case_when(
                           Genotype_group == "homo_HDR" ~ "D", #HBB+ 0  
                           Genotype_group == "HDR/HBD" ~ "B", #HBB+/HBB-- 0
                           Genotype_group == "HDR/SCD" ~ "A", #HBB+/HBB-- 0
                           Genotype_group == "HDR/SI_In" ~ "C", #HBB+/HBB- 0
                           Genotype_group == "HDR/SI_Out" ~ "E", #HBB+ 0
                           Genotype_group == "HDR/LD" ~ "F", #HBB+/HBB-- 0
                           Genotype_group == "HDR/LD" ~ "F", #HBB+/HBB-- 0
                           
                           
                           Genotype_group == "HBD/SI_In" ~ "G", #HBB+/HBB- 1
                           Genotype_group == "homo_HBD" ~ "H", #HBB+ 1
                           Genotype_group == "HBD/SI_Out" ~ "I", #HBB+/HBB-- 1
                           Genotype_group == "SCD/SI_In" ~ "J", #HBB/HBB- 2
                           Genotype_group == "homo_SCD" ~ "K", #HBB 2
                           Genotype_group == "SCD/SI_Out" ~ "L", #HBB/HBB-- 2
                           Genotype_group == "SI_In/SI_In" ~ "M", #HBB-/HBB- 3
                           Genotype_group == "homo_SI_In" ~ "N", #HBB- 3
                           Genotype_group == "SI_In/LD" ~ "O", #HBB-/HBB-- 3
                           Genotype_group == "SI_In/SI_Out" ~ "P", # HBB-/HBB-- 3
                           Genotype_group == "SI_Out/SI_Out" ~ "Q", #HBB--/HBB-- 4
                           Genotype_group == "SI_Out/LD" ~ "R", # HBB--/HBB-- 4
                           Genotype_group == "SI_Out/LI" ~ "S", #HBB--/HBB-- 4
                           Genotype_group == "homo_SI_Out" ~ "T", #HBB-- 4
                           Genotype_group == "homo_LD" ~ "U", #HBB-- 5
                           Genotype_group == "HBB-null" ~ "V" #HBB-null 6
)) %>%
  drop_na(Order) %>%
  arrange(Cell_type, Order)

table_all_genotype_R66SRNP_ <- table_all_genotype_R66SRNP_ %>%
  mutate(Group = case_when(Order %in% c("A","B","C","D","E","F") ~ "HBB-HDR",
                           Order %in% c("G","H","I") ~ "HBB-HBD",
                            Order %in% c("J","K","L") ~ "HBB-sickle",
                           Order %in% c("M","N","O","P") ~ "HBB-in frame SI",
                           Order %in% c("Q","R","S","T") ~ "HBB-out of frame SI",
                           Order %in% c("U") ~ "HBB-LD/LI",
                           Order %in% c("V") ~ "HBB-null"
                            
  )) 

ggplot(table_all_genotype_R66SRNP_, aes(y = perc, x = Cell_type, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
            stat = "alluvium", lode.guidance = "frontback",alpha = 1, fill = "white",
            color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = perc)) +
  scale_fill_manual(values = c("#91D1C2","#F39B7F","#E64B35","#DBDBDB","#3C5488","#00A087")) +
  #geom_col(width = .5, color = "black", size = 1/6) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

write.table(table_all_genotype_R66SRNP_, file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240723_table_all_genotype_R66SRNP_.csv', sep = ',' )


table_all_genotype_R66SRNP_group <- table_all_genotype_R66SRNP_ %>%
  group_by(Cell_type, Group) %>%
  summarize(N = sum(n)) %>%
  mutate(percG = case_when(Cell_type == "EI-IE" ~ N*100/714,
                          Cell_type == "BasoE" ~ N*100/2366,
                          Cell_type == "Early-OrthoE" ~ N*100/733,
                          Cell_type == "Early-PolyE" ~ N*100/3698,
                          Cell_type == "Late-OrthoE" ~ N*100/437,
                          Cell_type == "Late-PolyE" ~ N*100/793,
                          Cell_type == "Mid-OrthoE" ~ N*100/3444,
                          Cell_type == "ProE" ~ N*100/1359,
  ))

table_all_genotype_R66SRNP_group$Group <- factor(table_all_genotype_R66SRNP_group$Group, 
                                                         levels = c("HBB-HDR", "HBB-HBD",
                                                                    "HBB-sickle","HBB-in frame SI",
                                                                    "HBB-out of frame SI", "HBB-LD/LI",
                                                                    "HBB-null"))

ggplot(table_all_genotype_R66SRNP_group, aes(y = percG, x = Cell_type, fill = Group))+
  geom_bar(position="stack", stat="identity", width =0.5, color = "black") +
  scale_fill_manual(values = c("HBB-HBD"="#91D1C2",
                               "HBB-in frame SI"="#F39B7F",
                               "HBB-LD/LI"="#E64B35",
                               "HBB-null"="#DBDBDB",
                               "HBB-out of frame SI"="#3C5488",
                               "HBB-sickle"="#00A087")) +
  #geom_col(width = .5, color = "black", size = 1/6) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66-RNP_genotypes3.pdf',
       dpi = 300,
       device = 'pdf',
       width = 8,
       height = 8,
       units = 'in')

ggplot(table_all_genotype_R02RD_, aes(y = perc, x = Cell_type, fill = Genotype_group, alluvium = Order, stratum = Order) )+
  geom_text(stat = "stratum", aes(label = after_stat(fill), fontface = "bold"), vjust = 2, hjust=0, size = 1.8) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66-RNP_genotypes_labels.pdf',
       dpi = 300,
       device = 'pdf',
       width = 8,
       height = 8,
       units = 'in')


# R-66S RD
table_all_genotype_R66SRD <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R66S-RD") %>%
  filter(Cell_type %in% cell_type)

table_all_genotype_R66SRD_ <- table_all_genotype_R66SRD %>%
  group_by(Cell_type, Genotype_group) %>%
  filter(Genotype_group %in% genotypes_more_than_100) %>%
  count()

table_all_genotype_R66SRD %>%
  filter(Genotype_group %in% genotypes_more_than_100) %>%
  group_by(Cell_type) %>%
  count()

table_all_genotype_R66SRD_ <- table_all_genotype_R66SRD_ %>%
  mutate(perc = case_when(Cell_type == "EI-IE" ~ n*100/443,
                          Cell_type == "BasoE" ~ n*100/2182,
                          Cell_type == "Early-OrthoE" ~ n*100/667,
                          Cell_type == "Early-PolyE" ~ n*100/3872,
                          Cell_type == "Late-OrthoE" ~ n*100/559,
                          Cell_type == "Late-PolyE" ~ n*100/729,
                          Cell_type == "Mid-OrthoE" ~ n*100/3048,
                          Cell_type == "ProE" ~ n*100/1283,
  )) %>%
  arrange(match(Cell_type, cell_type)) %>%
  mutate(Cell_type = factor(Cell_type, levels=cell_type))

table_all_genotype_R66SRD_ <- table_all_genotype_R66SRD_ %>%
  mutate(Order = case_when(
    Genotype_group == "HDR/SCD" ~ "A", #HBB+/HBB-- 0
    Genotype_group == "HDR/HBD" ~ "B", #HBB+/HBB-- 0
    Genotype_group == "HDR/SI_In" ~ "C", #HBB+/HBB- 0
    Genotype_group == "homo_HDR" ~ "D", #HBB+ 0
    Genotype_group == "HDR/SI_Out" ~ "E", #HBB+ 0
    Genotype_group == "HDR/LD" ~ "F", #HBB+/HBB-- 0
    Genotype_group == "HBD/SI_In" ~ "G", #HBB+/HBB- 1
    Genotype_group == "homo_HBD" ~ "H", #HBB+ 1
    Genotype_group == "HBD/SI_Out" ~ "I", #HBB+/HBB-- 1
    Genotype_group == "SCD/SI_In" ~ "J", #HBB/HBB- 2
    Genotype_group == "homo_SCD" ~ "K", #HBB 2
    Genotype_group == "SCD/SI_Out" ~ "L", #HBB/HBB-- 2
    Genotype_group == "SI_In/SI_In" ~ "M", #HBB-/HBB- 3
    Genotype_group == "homo_SI_In" ~ "N", #HBB- 3
    Genotype_group == "SI_In/LD" ~ "O", #HBB-/HBB-- 3
    Genotype_group == "SI_In/SI_Out" ~ "P", # HBB-/HBB-- 3
    Genotype_group == "SI_Out/SI_Out" ~ "Q", #HBB--/HBB-- 4
    Genotype_group == "SI_Out/LD" ~ "R", # HBB--/HBB-- 4
    Genotype_group == "SI_Out/LI" ~ "S", #HBB--/HBB-- 4
    Genotype_group == "homo_SI_Out" ~ "T", #HBB-- 4
    Genotype_group == "homo_LD" ~ "U", #HBB-- 5
    Genotype_group == "HBB-null" ~ "V" #HBB-null 6
  )) %>%
  drop_na(Order) %>%
  arrange(Cell_type, Order)

table_all_genotype_R66SRD_ <- table_all_genotype_R66SRD_ %>%
  mutate(Group = case_when(Order %in% c("A","B","C","D","E","F") ~ "HBB-HDR",
                           Order %in% c("G","H","I") ~ "HBB-HBD",
                           Order %in% c("J","K","L") ~ "HBB-sickle",
                           Order %in% c("M","N","O","P") ~ "HBB-in frame SI",
                           Order %in% c("Q","R","S","T") ~ "HBB-out of frame SI",
                           Order %in% c("U") ~ "HBB-LD/LI",
                           Order %in% c("V") ~ "HBB-null"
                           
  )) 


ggplot(table_all_genotype_R66SRD_, aes(y = perc, x = Cell_type, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
    stat = "alluvium", lode.guidance = "frontback",alpha = 1, fill = "white",
    color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  #geom_text(stat = "stratum", aes(label = Genotype_group)) +
  scale_fill_manual(values = c("#91D1C2","#B09C85","#F39B7F","#E64B35","#DBDBDB","#3C5488","#00A087")) +
  #geom_col(width = .5, color = "black", size = 1/6) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

write.table(table_all_genotype_R66SRD_, file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240723_table_all_genotype_R66SRD_.csv', sep = ',' )


table_all_genotype_R66SRD_group <- table_all_genotype_R66SRD_ %>%
  group_by(Cell_type, Group) %>%
  summarize(N = sum(n)) %>%
  mutate(percG = case_when(Cell_type == "EI-IE" ~ N*100/443,
                          Cell_type == "BasoE" ~ N*100/2182,
                          Cell_type == "Early-OrthoE" ~ N*100/667,
                          Cell_type == "Early-PolyE" ~ N*100/3872,
                          Cell_type == "Late-OrthoE" ~ N*100/559,
                          Cell_type == "Late-PolyE" ~ N*100/729,
                          Cell_type == "Mid-OrthoE" ~ N*100/3048,
                          Cell_type == "ProE" ~ N*100/1283,
  ))

table_all_genotype_R66SRD_group$Group <- factor(table_all_genotype_R66SRD_group$Group, 
                                                 levels = c("HBB-HDR", "HBB-HBD",
                                                            "HBB-sickle","HBB-in frame SI",
                                                            "HBB-out of frame SI", "HBB-LD/LI",
                                                            "HBB-null"))

ggplot(table_all_genotype_R66SRD_group, aes(y = percG, x = Cell_type, fill = Group))+
  geom_bar(position="stack", stat="identity", width =0.5, color = "black") +
  scale_fill_manual(values = c("HBB-HDR" = "#B09C85",
                                "HBB-HBD"="#91D1C2",
                               "HBB-in frame SI"="#F39B7F",
                               "HBB-LD/LI"="#E64B35",
                               "HBB-null"="#DBDBDB",
                               "HBB-out of frame SI"="#3C5488",
                               "HBB-sickle"="#00A087")) +
  #geom_col(width = .5, color = "black", size = 1/6) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66S-RD_genotypes3.pdf',
       dpi = 300,
       device = 'pdf',
       width = 8,
       height = 8,
       units = 'in')


# R-02 RNP
table_all_genotype_R02RNP <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R02-RNP") %>%
  filter(Cell_type %in% cell_type)

table_all_genotype_R02RNP_ <- table_all_genotype_R02RNP %>%
  group_by(Cell_type, Genotype_group) %>%
  filter(Genotype_group %in% genotypes_more_than_100) %>%
  count()

table_all_genotype_R02RNP %>%
  filter(Genotype_group %in% genotypes_more_than_100) %>%
  group_by(Cell_type) %>%
  count()

table_all_genotype_R02RNP_ <- table_all_genotype_R02RNP_ %>%
  mutate(perc = case_when(Cell_type == "EI-IE" ~ n*100/498,
                          Cell_type == "BasoE" ~ n*100/2694,
                          Cell_type == "Early-OrthoE" ~ n*100/756,
                          Cell_type == "Early-PolyE" ~ n*100/4138,
                          Cell_type == "Late-OrthoE" ~ n*100/457,
                          Cell_type == "Late-PolyE" ~ n*100/872,
                          Cell_type == "Mid-OrthoE" ~ n*100/4144,
                          Cell_type == "ProE" ~ n*100/1495,
  )) %>%
  arrange(match(Cell_type, cell_type)) %>%
  mutate(Cell_type = factor(Cell_type, levels=cell_type))

table_all_genotype_R02RNP_ <- table_all_genotype_R02RNP_ %>%
  mutate(Order = case_when(
    Genotype_group == "HDR/SCD" ~ "A", #HBB+/HBB-- 0
    Genotype_group == "HDR/HBD" ~ "B", #HBB+/HBB-- 0
    Genotype_group == "HDR/SI_In" ~ "C", #HBB+/HBB- 0
    Genotype_group == "homo_HDR" ~ "D", #HBB+ 0
    Genotype_group == "HDR/SI_Out" ~ "E", #HBB+ 0
    Genotype_group == "HDR/LD" ~ "F", #HBB+/HBB-- 0
    Genotype_group == "HBD/SI_In" ~ "G", #HBB+/HBB- 1
    Genotype_group == "homo_HBD" ~ "H", #HBB+ 1
    Genotype_group == "HBD/SI_Out" ~ "I", #HBB+/HBB-- 1
    Genotype_group == "SCD/SI_In" ~ "J", #HBB/HBB- 2
    Genotype_group == "homo_SCD" ~ "K", #HBB 2
    Genotype_group == "SCD/SI_Out" ~ "L", #HBB/HBB-- 2
    Genotype_group == "SI_In/SI_In" ~ "M", #HBB-/HBB- 3
    Genotype_group == "homo_SI_In" ~ "N", #HBB- 3
    Genotype_group == "SI_In/LD" ~ "O", #HBB-/HBB-- 3
    Genotype_group == "SI_In/SI_Out" ~ "P", # HBB-/HBB-- 3
    Genotype_group == "SI_Out/SI_Out" ~ "Q", #HBB--/HBB-- 4
    Genotype_group == "SI_Out/LD" ~ "R", # HBB--/HBB-- 4
    Genotype_group == "SI_Out/LI" ~ "S", #HBB--/HBB-- 4
    Genotype_group == "homo_SI_Out" ~ "T", #HBB-- 4
    Genotype_group == "homo_LD" ~ "U", #HBB-- 5
    Genotype_group == "HBB-null" ~ "V" #HBB-null 6
  )) %>%
  drop_na(Order) %>%
  arrange(Cell_type, Order)

table_all_genotype_R02RNP_ <- table_all_genotype_R02RNP_ %>%
  mutate(Group = case_when(Order %in% c("A","B","C","D","E","F") ~ "HBB-HDR",
                           Order %in% c("G","H","I") ~ "HBB-HBD",
                           Order %in% c("J","K","L") ~ "HBB-sickle",
                           Order %in% c("M","N","O","P") ~ "HBB-in frame SI",
                           Order %in% c("Q","R","S","T") ~ "HBB-out of frame SI",
                           Order %in% c("U") ~ "HBB-LD/LI",
                           Order %in% c("V") ~ "HBB-null"
                           
  )) 


ggplot(table_all_genotype_R02RNP_, aes(y = perc, x = Cell_type, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
    stat = "alluvium", lode.guidance = "frontback",alpha = 1, fill = "white",
    color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  scale_fill_manual(values = c("#91D1C2","#F39B7F","#E64B35","#DBDBDB","#3C5488","#00A087")) +
  #geom_col(width = .5, color = "black", size = 1/6) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

write.table(table_all_genotype_R02RNP_, file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240723_table_all_genotype_R02RNP_.csv', sep = ',' )

table_all_genotype_R02RNP_group <- table_all_genotype_R02RNP_ %>%
  group_by(Cell_type, Group) %>%
  summarize(N = sum(n)) %>%
  mutate(percG = case_when(Cell_type == "EI-IE" ~ N*100/498,
                          Cell_type == "BasoE" ~ N*100/2694,
                          Cell_type == "Early-OrthoE" ~ N*100/756,
                          Cell_type == "Early-PolyE" ~ N*100/4138,
                          Cell_type == "Late-OrthoE" ~ N*100/457,
                          Cell_type == "Late-PolyE" ~ N*100/872,
                          Cell_type == "Mid-OrthoE" ~ N*100/4144,
                          Cell_type == "ProE" ~ N*100/1495,
  ))

table_all_genotype_R02RNP_group$Group <- factor(table_all_genotype_R02RNP_group$Group, 
                                                 levels = c("HBB-HDR", "HBB-HBD",
                                                            "HBB-sickle","HBB-in frame SI",
                                                            "HBB-out of frame SI", "HBB-LD/LI",
                                                            "HBB-null"))

ggplot(table_all_genotype_R02RNP_group, aes(y = percG, x = Cell_type, fill = Group))+
  geom_bar(position="stack", stat="identity", width =0.5, color = "black") +
  scale_fill_manual(values = c("HBB-HBD"="#91D1C2",
                               "HBB-in frame SI"="#F39B7F",
                               "HBB-LD/LI"="#E64B35",
                               "HBB-null"="#DBDBDB",
                               "HBB-out of frame SI"="#3C5488",
                               "HBB-sickle"="#00A087")) +
  #geom_col(width = .5, color = "black", size = 1/6) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02-RNP_genotypes3.pdf',
       dpi = 300,
       device = 'pdf',
       width = 8,
       height = 8,
       units = 'in')

# R-02 RD
table_all_genotype_R02RD <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R02-RD") %>%
  filter(Cell_type %in% cell_type)

table_all_genotype_R02RD_ <- table_all_genotype_R02RD %>%
  group_by(Cell_type, Genotype_group) %>%
  filter(Genotype_group %in% genotypes_more_than_100) %>%
  count()

table_all_genotype_R02RD %>%
  filter(Genotype_group %in% genotypes_more_than_100) %>%
  group_by(Cell_type) %>%
  count()

table_all_genotype_R02RD_ <- table_all_genotype_R02RD_ %>%
  mutate(perc = case_when(Cell_type == "EI-IE" ~ n*100/349,
                          Cell_type == "BasoE" ~ n*100/2558,
                          Cell_type == "Early-OrthoE" ~ n*100/672,
                          Cell_type == "Early-PolyE" ~ n*100/4375,
                          Cell_type == "Late-OrthoE" ~ n*100/480,
                          Cell_type == "Late-PolyE" ~ n*100/869,
                          Cell_type == "Mid-OrthoE" ~ n*100/3157,
                          Cell_type == "ProE" ~ n*100/1536,
  )) %>%
  arrange(match(Cell_type, cell_type)) %>%
  mutate(Cell_type = factor(Cell_type, levels=cell_type))

table_all_genotype_R02RD_ <- table_all_genotype_R02RD_ %>%
  mutate(Order = case_when(
    Genotype_group == "HDR/SCD" ~ "A", #HBB+/HBB-- 0
    Genotype_group == "HDR/HBD" ~ "B", #HBB+/HBB-- 0
    Genotype_group == "HDR/SI_In" ~ "C", #HBB+/HBB- 0
    Genotype_group == "homo_HDR" ~ "D", #HBB+ 0
    Genotype_group == "HDR/SI_Out" ~ "E", #HBB+ 0
    Genotype_group == "HDR/LD" ~ "F", #HBB+/HBB-- 0
    Genotype_group == "HBD/SI_In" ~ "G", #HBB+/HBB- 1
    Genotype_group == "homo_HBD" ~ "H", #HBB+ 1
    Genotype_group == "HBD/SI_Out" ~ "I", #HBB+/HBB-- 1
    Genotype_group == "SCD/SI_In" ~ "J", #HBB/HBB- 2
    Genotype_group == "homo_SCD" ~ "K", #HBB 2
    Genotype_group == "SCD/SI_Out" ~ "L", #HBB/HBB-- 2
    Genotype_group == "SI_In/SI_In" ~ "M", #HBB-/HBB- 3
    Genotype_group == "homo_SI_In" ~ "N", #HBB- 3
    Genotype_group == "SI_In/LD" ~ "O", #HBB-/HBB-- 3
    Genotype_group == "SI_In/SI_Out" ~ "P", # HBB-/HBB-- 3
    Genotype_group == "SI_Out/SI_Out" ~ "Q", #HBB--/HBB-- 4
    Genotype_group == "SI_Out/LD" ~ "R", # HBB--/HBB-- 4
    Genotype_group == "SI_Out/LI" ~ "S", #HBB--/HBB-- 4
    Genotype_group == "homo_SI_Out" ~ "T", #HBB-- 4
    Genotype_group == "homo_LD" ~ "U", #HBB-- 5
    Genotype_group == "HBB-null" ~ "V" #HBB-null 6
  )) %>%
  drop_na(Order) %>%
  arrange(Cell_type, Order)

table_all_genotype_R02RD_ <- table_all_genotype_R02RD_ %>%
  mutate(Group = case_when(Order %in% c("A","B","C","D","E","F") ~ "HBB-HDR",
                           Order %in% c("G","H","I") ~ "HBB-HBD",
                           Order %in% c("J","K","L") ~ "HBB-sickle",
                           Order %in% c("M","N","O","P") ~ "HBB-in frame SI",
                           Order %in% c("Q","R","S","T") ~ "HBB-out of frame SI",
                           Order %in% c("U") ~ "HBB-LD/LI",
                           Order %in% c("V") ~ "HBB-null"
                           
  ))  


ggplot(table_all_genotype_R02RD_, aes(y = perc, x = Cell_type, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
    stat = "alluvium", lode.guidance = "frontback",alpha = 1, fill = "white",
    color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  scale_fill_manual(values = c("#91D1C2","#B09C85","#F39B7F","#E64B35","#DBDBDB","#3C5488","#00A087")) +
  #geom_col(width = .5, color = "black", size = 1/6) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

write.table(table_all_genotype_R02RD_, file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240723_table_all_genotype_R02RD_.csv', sep = ',' )

table_all_genotype_R02RD_group <- table_all_genotype_R02RD_ %>%
  group_by(Cell_type, Group) %>%
  summarize(N = sum(n)) %>%
  mutate(percG = case_when(Cell_type == "EI-IE" ~ N*100/349,
                          Cell_type == "BasoE" ~ N*100/2558,
                          Cell_type == "Early-OrthoE" ~ N*100/672,
                          Cell_type == "Early-PolyE" ~ N*100/4375,
                          Cell_type == "Late-OrthoE" ~ N*100/480,
                          Cell_type == "Late-PolyE" ~ N*100/869,
                          Cell_type == "Mid-OrthoE" ~ N*100/3157,
                          Cell_type == "ProE" ~ N*100/1536,
  ))

table_all_genotype_R02RD_group$Group <- factor(table_all_genotype_R02RD_group$Group, 
                                                levels = c("HBB-HDR", "HBB-HBD",
                                                           "HBB-sickle","HBB-in frame SI",
                                                           "HBB-out of frame SI", "HBB-LD/LI",
                                                           "HBB-null"))

ggplot(table_all_genotype_R02RD_group, aes(y = percG, x = Cell_type, fill = Group))+
  geom_bar(position="stack", stat="identity", width =0.5, color = "black") +
  scale_fill_manual(values = c("HBB-HDR" = "#B09C85",
                               "HBB-HBD"="#91D1C2",
                               "HBB-in frame SI"="#F39B7F",
                               "HBB-LD/LI"="#E64B35",
                               "HBB-null"="#DBDBDB",
                               "HBB-out of frame SI"="#3C5488",
                               "HBB-sickle"="#00A087")) +
  #geom_col(width = .5, color = "black", size = 1/6) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02-RD_genotypes3.pdf',
       dpi = 300,
       device = 'pdf',
       width = 8,
       height = 8,
       units = 'in')

################## Genotype composition by cell type ###############
### 1. All genotypes
### 2. By cell type instead of by treatment
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")
table_genotype_comp <- table_all_genotype %>%
  filter(Cell_type %in% cell_type) %>%
  filter(treatment != "UT")

table_genotype_comp <- table_genotype_comp %>%
  mutate(Order = case_when(
    Genotype_group == "homo_HDR" ~ "A0", #HBB+ 0  
    Genotype_group == "HDR/HBD" ~ "A1", #HBB+/HBB-- 0
    Genotype_group == "HDR/SCD" ~ "A2", #HBB+/HBB-- 0
    Genotype_group == "HDR/SI_In" ~ "A3", #HBB+/HBB- 0
    Genotype_group == "HDR/SI_Out" ~ "A4", #HBB+ 0
    Genotype_group == "HDR/LD" ~ "A5", #HBB+/HBB-- 0
    Genotype_group == "HDR/LD" ~ "A6", #HBB+/HBB-- 0
    Genotype_group == "homo_HBD" ~ "B0", #HBB+ 1
    Genotype_group == "HBD/SCD" ~ "B1", #HBB+ 1
    Genotype_group == "HBD/SI_In" ~ "B2", #HBB+/HBB- 1
    Genotype_group == "HBD/SI_Out" ~ "B3", #HBB+/HBB-- 1
    Genotype_group == "HBD/LD" ~ "B4", #HBB+/HBB-- 1
    Genotype_group == "HBD/LI" ~ "B5", #HBB+/HBB-- 1
    Genotype_group == "homo_SCD" ~ "C0", #HBB 2
    Genotype_group == "SCD/SI_In" ~ "C1", #HBB/HBB- 2
    Genotype_group == "SCD/SI_Out" ~ "C2", #HBB/HBB-- 2
    Genotype_group == "SCD/LD" ~ "C3", #HBB/HBB-- 2
    Genotype_group == "SCD/LI" ~ "C4", #HBB/HBB-- 2
    Genotype_group == "homo_SI_In" ~ "D0", #HBB- 3
    Genotype_group == "SI_In/SI_In" ~ "D1", #HBB-/HBB- 3
    Genotype_group == "SI_In/SI_Out" ~ "D2", # HBB-/HBB-- 3
    Genotype_group == "SI_In/LD" ~ "D3", #HBB-/HBB-- 3
    Genotype_group == "SI_In/LI" ~ "D4", #HBB-/HBB-- 3
    Genotype_group == "homo_SI_Out" ~ "E0", #HBB-- 4
    Genotype_group == "SI_Out/SI_Out" ~ "E1", #HBB--/HBB-- 4
    Genotype_group == "SI_Out/LD" ~ "E2", # HBB--/HBB-- 4
    Genotype_group == "SI_Out/LI" ~ "E3", #HBB--/HBB-- 4    
    Genotype_group == "homo_LD" ~ "F0", #HBB-- 5
    Genotype_group == "LD/LD" ~ "F1", #HBB-- 5
    Genotype_group == "LD/LI" ~ "F2", #HBB-- 5
    Genotype_group == "homo_LI" ~ "G0", #HBB-- 5
    Genotype_group == "LI/LI" ~ "G1", #HBB-- 5
    Genotype_group == "HBB-null" ~ "H0" #HBB-null 6
  )) %>%
    drop_na(Order) %>%
  mutate(Group = case_when(Order %in% c("A0","A1","A2","A3","A4","A5","A6") ~ "HDR group",
                           Order %in% c("B0","B1","B2","B3","B4","B5") ~ "HBD group",
                           Order %in% c("C0","C1","C2","C3","C4") ~ "SCD group",
                           Order %in% c("D0","D1","D2","D3","D4") ~ "SI_In group",
                           Order %in% c("E0","E1","E2","E3") ~ "SI_Out group",
                           Order %in% c("F0","F1","F2","G0","G1") ~ "LD/LI group",
                           Order %in% c("H0") ~ "HBB-null"
                           
  )) %>%
    drop_na(Group)

genotype_counts <- table_genotype_comp %>%
  group_by(treatment, Cell_type, Genotype_group, Order, Group) %>%
  count() %>%
  group_by(Cell_type, treatment) %>% 
  mutate(total_n = sum(n),            
         perc = n / total_n*100) %>%     
  ungroup() %>%
  select(-total_n) %>% 
  group_by(Cell_type, treatment, Group) %>% 

  
  mutate(Cell_type = factor(Cell_type, levels=cell_type)) %>%
  arrange(Cell_type, Order) 

genotype_counts$Group <- factor(genotype_counts$Group, 
                         levels = c("HDR group", "HBD group",
                                    "SCD group","SI_In group",
                                    "SI_Out group", "LD/LI group",
                                    "HBB-null"))
genotype_counts$treatment <- factor(genotype_counts$treatment, 
                                levels = c("R02-RNP", "R66S-RNP", "R02-RD", "R66S-RD"))

genotype_counts_grouped <- genotype_counts %>%
  group_by(treatment, Cell_type, Group) %>%
  mutate(percG = sum(perc)) %>%
  group_by(treatment, Cell_type, Group, percG) %>%
  count()

#write.table(genotype_counts, file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/Manuscript/Tables/Supplementary.csv', sep = ',')
for (i in cell_type){
  ggplot(subset(genotype_counts_grouped, subset = Cell_type == i), aes(y = percG, x = treatment, fill = Group))+
    geom_bar(position="stack", stat="identity", width =0.8, color = "black") +
    scale_fill_manual(values = c("HDR group" = "#B09C85",
                                 "HBD group"="#91D1C2",
                                 "SI_In group"="#F39B7F",
                                 "LD/LI group"="#E64B35",
                                 "HBB-null"="#DBDBDB",
                                 "SI_Out group"="#3C5488",
                                 "SCD group"="#00A087")) +
    scale_y_continuous(NULL, expand = c(0,0)) +
    cowplot::theme_minimal_hgrid() +
    ylab("") +
    xlab("") +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black", size = 18),
          axis.text.y = element_text(face ="bold", color = "black", size = 18),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          legend.position = "none")
  
  ggsave(file = paste0('/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/Fig2g_by_cell_type_', i, '2.pdf'),
         dpi = 300,
         device = 'pdf',
         width = 4,
         height = 10,
         units = 'in')
}


############ Genotype composition (count) by cell type: X-axis: Genotype group vs Y-axis: Frequency by (treatment, cell type) ################

# R-02 RNP
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

table_all_genotype_by_celltype <- table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  filter(treatment != "UT") 

table_all_genotype_by_celltype <- table_all_genotype_by_celltype %>%
  mutate(HBG_cluster = case_when(Normalized_HBG <= 2 ~ "HBG_low",
                                 Normalized_HBG > 2 ~ "HBG_high"))

table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_low" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG low)"
table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_high" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG high)"
# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype %>%
  filter(treatment == "R02-RNP") %>%
  group_by(Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  mutate(total = sum(count),
         ratio = count / total) %>%
  filter(count >= 100) %>%
  arrange(desc(ratio)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE(HBG high)", "Late-OrthoE(HBG low)", 
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype$Cell_type <- factor(
  table_all_genotype_by_celltype$Cell_type, 
  levels = cell_type_order
)

# Calculate ratios - ratio of each Genotype within each Cell_type
plot_data <- table_all_genotype_by_celltype %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%  # Group by Cell_type FIRST
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%  # Then calculate ratio within each Cell_type
  mutate(total = sum(count),
         ratio = count / total)

# Re-apply the Cell_type factor levels to plot_data
plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RNP (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
# R-02 RD

cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

table_all_genotype_by_celltype <- table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  filter(treatment != "UT")

table_all_genotype_by_celltype <- table_all_genotype_by_celltype %>%
  mutate(HBG_cluster = case_when(Normalized_HBG <= 2 ~ "HBG_low",
                                 Normalized_HBG > 2 ~ "HBG_high"))

table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_low" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG low)"
table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_high" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG high)"
# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)
# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE(HBG high)", "Late-OrthoE(HBG low)", 
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype$Cell_type <- factor(
  table_all_genotype_by_celltype$Cell_type, 
  levels = cell_type_order
)

# Then plot
ggplot(subset(table_all_genotype_by_celltype, subset = treatment == "R02-RD"), 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-02 RD (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12))


# R-66S RNP
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

table_all_genotype_by_celltype <- table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  filter(treatment != "UT")

table_all_genotype_by_celltype <- table_all_genotype_by_celltype %>%
  mutate(HBG_cluster = case_when(Normalized_HBG <= 2 ~ "HBG_low",
                                 Normalized_HBG > 2 ~ "HBG_high"))

table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_low" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG low)"
table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_high" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG high)"
# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)
# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE(HBG high)", "Late-OrthoE(HBG low)", 
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype$Cell_type <- factor(
  table_all_genotype_by_celltype$Cell_type, 
  levels = cell_type_order
)

# Then plot
ggplot(subset(table_all_genotype_by_celltype, subset = treatment == "R66S-RNP"), 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-66S RNP (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12))

# R-66S RD

cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

table_all_genotype_by_celltype <- table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  filter(treatment != "UT")

table_all_genotype_by_celltype <- table_all_genotype_by_celltype %>%
  mutate(HBG_cluster = case_when(Normalized_HBG <= 2 ~ "HBG_low",
                                 Normalized_HBG > 2 ~ "HBG_high"))

table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_low" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG low)"
table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_high" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG high)"
# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)
# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE(HBG high)", "Late-OrthoE(HBG low)", 
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype$Cell_type <- factor(
  table_all_genotype_by_celltype$Cell_type, 
  levels = cell_type_order
)

# Then plot
ggplot(subset(table_all_genotype_by_celltype, subset = treatment == "R66S-RD"), 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-66S RD (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12))



############ Genotype composition (count) by cell type and separated by HBG expression: X-axis: Genotype group vs Y-axis: Frequency by (treatment, cell type) ###########
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

table_all_genotype_by_celltype <- table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  filter(treatment != "UT")

table_all_genotype_by_celltype_HBG_low <- table_all_genotype_by_celltype %>%
  filter(Normalized_HBG <= 2)

table_all_genotype_by_celltype_HBG_high <- table_all_genotype_by_celltype %>%
  filter(Normalized_HBG > 2)
## HBG low
# R-02 RNP

# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE",
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type, 
  levels = cell_type_order
)

# Filter data to only include genotypes in genotype_order
plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RNP", 
         Genotype_group %in% genotype_order)  # ADD THIS LINE

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-02 RNP (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# R-02 RD

# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE",
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type, 
  levels = cell_type_order
)

# Filter data to only include genotypes in genotype_order
plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RD", 
         Genotype_group %in% genotype_order)  # ADD THIS LINE

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-02 RD (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))


# R-66S RNP

# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE",
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type, 
  levels = cell_type_order
)

# Filter data to only include genotypes in genotype_order
plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RNP", 
         Genotype_group %in% genotype_order)  # ADD THIS LINE

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-66S RNP (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# R-66S RD

# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE",
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type, 
  levels = cell_type_order
)

# Filter data to only include genotypes in genotype_order
plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RD", 
         Genotype_group %in% genotype_order)  # ADD THIS LINE

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-66S RD (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))



## HBG high
# R-02 RNP

# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE",
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type, 
  levels = cell_type_order
)

# Filter data to only include genotypes in genotype_order
plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RNP", 
         Genotype_group %in% genotype_order)  # ADD THIS LINE

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-02 RNP (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# R-02 RD

# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE",
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type, 
  levels = cell_type_order
)

# Filter data to only include genotypes in genotype_order
plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RD", 
         Genotype_group %in% genotype_order)  # ADD THIS LINE

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-02 RD (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))


# R-66S RNP

# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE",
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type, 
  levels = cell_type_order
)

# Filter data to only include genotypes in genotype_order
plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RNP", 
         Genotype_group %in% genotype_order)  # ADD THIS LINE

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-66S RNP (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# R-66S RD

# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE",
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type, 
  levels = cell_type_order
)

# Filter data to only include genotypes in genotype_order
plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RD", 
         Genotype_group %in% genotype_order)  # ADD THIS LINE

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "count", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype Group") +
  ggtitle("R-66S RD (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))


############ Genotype composition (ratio) by cell type: X-axis: Genotype group vs Y-axis: Frequency by (treatment, cell type) ################

cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

table_all_genotype_by_celltype <- table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  filter(treatment != "UT") 

table_all_genotype_by_celltype <- table_all_genotype_by_celltype %>%
mutate(HBG_cluster = case_when(Normalized_HBG <= 2 ~ "HBG_low",
                                 Normalized_HBG > 2 ~ "HBG_high"))

table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_low" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG low)"
table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_high" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG high)"
# R-02 RNP
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")
table_all_genotype_by_celltype <- table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  filter(treatment != "UT")

table_all_genotype_by_celltype <- table_all_genotype_by_celltype %>%
  mutate(HBG_cluster = case_when(Normalized_HBG <= 2 ~ "HBG_low",
                                 Normalized_HBG > 2 ~ "HBG_high"))

table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_low" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG low)"
table_all_genotype_by_celltype$Cell_type[table_all_genotype_by_celltype$HBG_cluster == "HBG_high" & table_all_genotype_by_celltype$Cell_type == "Late-OrthoE"] <- "Late-OrthoE(HBG high)"

# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE(HBG high)", "Late-OrthoE(HBG low)", 
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype$Cell_type <- factor(
  table_all_genotype_by_celltype$Cell_type, 
  levels = cell_type_order
)

# Calculate ratios - ratio of each Genotype within each Cell_type
plot_data <- table_all_genotype_by_celltype %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

# Re-apply the Cell_type factor levels to plot_data
plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RNP (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))


# R-02 RD


# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE(HBG high)", "Late-OrthoE(HBG low)", 
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype$Cell_type <- factor(
  table_all_genotype_by_celltype$Cell_type, 
  levels = cell_type_order
)

# Calculate ratios - ratio of each Genotype within each Cell_type
plot_data <- table_all_genotype_by_celltype %>%
  filter(treatment == "R02-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

# Re-apply the Cell_type factor levels to plot_data
plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RD (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))


# R-66S RNP


# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE(HBG high)", "Late-OrthoE(HBG low)", 
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype$Cell_type <- factor(
  table_all_genotype_by_celltype$Cell_type, 
  levels = cell_type_order
)

# Calculate ratios - ratio of each Genotype within each Cell_type
plot_data <- table_all_genotype_by_celltype %>%
  filter(treatment == "R66S-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

# Re-apply the Cell_type factor levels to plot_data
plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RNP (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-66S RD
# 

# Pre-calculate order by total frequency
genotype_order <- table_all_genotype_by_celltype %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

# Define your custom order
cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", 
                     "Early-OrthoE", "Mid-OrthoE", 
                     "Late-OrthoE(HBG high)", "Late-OrthoE(HBG low)", 
                     "EI-IE")

# Reorder the factor in your data
table_all_genotype_by_celltype$Cell_type <- factor(
  table_all_genotype_by_celltype$Cell_type, 
  levels = cell_type_order
)

# Calculate ratios - ratio of each Genotype within each Cell_type
plot_data <- table_all_genotype_by_celltype %>%
  filter(treatment == "R66S-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

# Re-apply the Cell_type factor levels to plot_data
plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

# Then plot
ggplot(plot_data, 
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RD (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
############ Genotype composition (ratio) by cell type and separated by HBG expression: X-axis: Genotype group vs Y-axis: Frequency by (treatment, cell type) ###########
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

table_all_genotype_by_celltype <- table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  filter(treatment != "UT")

table_all_genotype_by_celltype_HBG_low <- table_all_genotype_by_celltype %>%
  filter(Normalized_HBG <= 2)

table_all_genotype_by_celltype_HBG_high <- table_all_genotype_by_celltype %>%
  filter(Normalized_HBG > 2)
## HBG low
# 
# R-02 RNP (HBG low)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                     "Early-OrthoE", "Mid-OrthoE",
                     "Late-OrthoE",
                     "EI-IE")

table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type,
  levels = cell_type_order
)

# Calculate ratios - ratio of each Genotype within each Cell_type
plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RNP (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-02 RD (HBG low)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RD (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-66S RNP (HBG low)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RNP (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-66S RD (HBG low)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RD (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

## HBG high
# 
# R-02 RNP (HBG high)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RNP (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-02 RD (HBG high)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RD (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-66S RNP (HBG high)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RNP (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-66S RD (HBG high)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RD (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))


### Combined R-02 RNP
# First, combine the two datasets and add HBG_cluster label
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

# Add HBG_cluster identifier to each dataset
table_all_genotype_by_celltype_HBG_low_labeled <- table_all_genotype_by_celltype_HBG_low %>%
  mutate(HBG_status = "HBG low")

table_all_genotype_by_celltype_HBG_high_labeled <- table_all_genotype_by_celltype_HBG_high %>%
  mutate(HBG_status = "HBG high")


table_combined <- bind_rows(
  table_all_genotype_by_celltype_HBG_low_labeled,
  table_all_genotype_by_celltype_HBG_high_labeled
)

genotype_order <- table_combined %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                     "Early-OrthoE", "Mid-OrthoE",
                     "Late-OrthoE",
                     "EI-IE")

table_combined$Cell_type <- factor(table_combined$Cell_type, levels = cell_type_order)
table_combined$HBG_status <- factor(table_combined$HBG_status, levels = c("HBG low", "HBG high"))


# Calculate ratios
plot_data <- table_combined %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

# Create interaction for grouping
plot_data <- plot_data %>%
  mutate(Cell_HBG = interaction(Cell_type, HBG_status))

# Plot with HBG_status shown by pattern or alpha
ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = position_dodge2(width = 0.9, preserve = "single"), 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RNP: HBG low (lighter) vs HBG high (darker)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 14),
        axis.text.y = element_text(face = "bold", color = "black", size = 14),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

# 
# R-02 RD
# 
genotype_order <- table_combined %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

plot_data <- table_combined %>%
  filter(treatment == "R02-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = position_dodge2(width = 0.9, preserve = "single"), 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RD: HBG low (lighter) vs HBG high (darker), cell >= 100") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 14),
        axis.text.y = element_text(face = "bold", color = "black", size = 14),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

# 
# R-66S RNP
# 
genotype_order <- table_combined %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

plot_data <- table_combined %>%
  filter(treatment == "R66S-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = position_dodge2(width = 0.9, preserve = "single"), 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RNP: HBG low (lighter) vs HBG high (darker), cell >= 100") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 14),
        axis.text.y = element_text(face = "bold", color = "black", size = 14),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

# 
# R-66S RD
# 
genotype_order <- table_combined %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

plot_data <- table_combined %>%
  filter(treatment == "R66S-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = position_dodge2(width = 0.9, preserve = "single"), 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RD: HBG low (lighter) vs HBG high (darker), cell >= 100") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 14),
        axis.text.y = element_text(face = "bold", color = "black", size = 14),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5))



############ Genotype composition (ratio) by cell type and separated by HBG expression: X-axis: Genotype group vs Y-axis: Frequency by (treatment, cell type) ###########
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

table_all_genotype_by_celltype <- table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  filter(treatment != "UT")

table_all_genotype_by_celltype_HBG_low <- table_all_genotype_by_celltype %>%
  filter(Normalized_HBG <= 2)

table_all_genotype_by_celltype_HBG_high <- table_all_genotype_by_celltype %>%
  filter(Normalized_HBG > 2)
## HBG low
# 
# R-02 RNP (HBG low)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                     "Early-OrthoE", "Mid-OrthoE",
                     "Late-OrthoE",
                     "EI-IE")

table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type,
  levels = cell_type_order
)

# Calculate ratios - ratio of each Genotype within each Cell_type
plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RNP (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-02 RD (HBG low)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R02-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RD (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-66S RNP (HBG low)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RNP (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-66S RD (HBG low)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_low %>%
  filter(treatment == "R66S-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RD (HBG low, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

## HBG high
# 
# R-02 RNP (HBG high)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RNP (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-02 RD (HBG high)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R02-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RD (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-66S RNP (HBG high)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RNP (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))

# 
# R-66S RD (HBG high)
# 
genotype_order <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type,
  levels = cell_type_order
)

plot_data <- table_all_genotype_by_celltype_HBG_high %>%
  filter(treatment == "R66S-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), y = ratio, fill = Cell_type)) +
  geom_bar(position = "dodge", stat = "identity", width = 0.8, color = "black") +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RD (HBG high, cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 18),
        axis.text.y = element_text(face = "bold", color = "black", size = 18),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5))


### Combined R-02 RNP
# First, combine the two datasets and add HBG_cluster label
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

# Add HBG_cluster identifier to each dataset
table_all_genotype_by_celltype_HBG_low_labeled <- table_all_genotype_by_celltype_HBG_low %>%
  mutate(HBG_status = "HBG low")

table_all_genotype_by_celltype_HBG_high_labeled <- table_all_genotype_by_celltype_HBG_high %>%
  mutate(HBG_status = "HBG high")


table_combined <- bind_rows(
  table_all_genotype_by_celltype_HBG_low_labeled,
  table_all_genotype_by_celltype_HBG_high_labeled
)

genotype_order <- table_combined %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                     "Early-OrthoE", "Mid-OrthoE",
                     "Late-OrthoE",
                     "EI-IE")

table_combined$Cell_type <- factor(table_combined$Cell_type, levels = cell_type_order)
table_combined$HBG_status <- factor(table_combined$HBG_status, levels = c("HBG low", "HBG high"))


# Calculate ratios
plot_data <- table_combined %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

# Create interaction for grouping
plot_data <- plot_data %>%
  mutate(Cell_HBG = interaction(Cell_type, HBG_status))

# Plot with HBG_status shown by pattern or alpha
ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = position_dodge2(width = 0.9, preserve = "single"), 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RNP: HBG low (lighter) vs HBG high (darker)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 14),
        axis.text.y = element_text(face = "bold", color = "black", size = 14),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

# 
# R-02 RD
# 
genotype_order <- table_combined %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

plot_data <- table_combined %>%
  filter(treatment == "R02-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = position_dodge2(width = 0.9, preserve = "single"), 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-02 RD: HBG low (lighter) vs HBG high (darker), cell >= 100") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 14),
        axis.text.y = element_text(face = "bold", color = "black", size = 14),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

# 
# R-66S RNP
# 
genotype_order <- table_combined %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

plot_data <- table_combined %>%
  filter(treatment == "R66S-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = position_dodge2(width = 0.9, preserve = "single"), 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RNP: HBG low (lighter) vs HBG high (darker), cell >= 100") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 14),
        axis.text.y = element_text(face = "bold", color = "black", size = 14),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

# 
# R-66S RD
# 
genotype_order <- table_combined %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

plot_data <- table_combined %>%
  filter(treatment == "R66S-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Genotype_group, levels = genotype_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = position_dodge2(width = 0.9, preserve = "single"), 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Genotype Group") +
  ggtitle("R-66S RD: HBG low (lighter) vs HBG high (darker), cell >= 100") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 14),
        axis.text.y = element_text(face = "bold", color = "black", size = 14),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5))




############ Genotype composition (ratio) by cell type and separated by HBG expression: X-axis: Genotype group vs Y-axis: Relative ratio of each genotype ###########

### Combined R-02 RNP
# First, combine the two datasets and add HBG_cluster label
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

# Add HBG_cluster identifier to each dataset
table_all_genotype_by_celltype_HBG_low_labeled <- table_all_genotype_by_celltype_HBG_low %>%
  mutate(HBG_status = "HBG low")

table_all_genotype_by_celltype_HBG_high_labeled <- table_all_genotype_by_celltype_HBG_high %>%
  mutate(HBG_status = "HBG high")


table_combined <- bind_rows(
  table_all_genotype_by_celltype_HBG_low_labeled,
  table_all_genotype_by_celltype_HBG_high_labeled
)

# R-02 RNP

genotype_order <- table_combined %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                     "Early-OrthoE", "Mid-OrthoE",
                     "Late-OrthoE",
                     "EI-IE")

table_combined$Cell_type <- factor(table_combined$Cell_type, levels = cell_type_order)
table_combined$HBG_status <- factor(table_combined$HBG_status, levels = c("HBG low", "HBG high"))

# Calculate ratios
plot_data <- table_combined %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, Genotype_group) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

# Plot with HBG_status shown by pattern or alpha
ggplot(plot_data,
       aes(x = factor(Cell_type, levels = cell_type_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = "stack", 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Cell Type") +
  facet_wrap(~factor(Genotype_group, levels = genotype_order)) +
  ggtitle("R-02 RNP: HBG low (lighter) vs HBG high (darker)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 10),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 10, face = "bold"))


# R-02 RD

genotype_order <- table_combined %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

plot_data <- table_combined %>%
  filter(treatment == "R02-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, Genotype_group) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Cell_type, levels = cell_type_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = "stack", 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Cell Type") +
  facet_wrap(~factor(Genotype_group, levels = genotype_order)) +
  ggtitle("R-02 RD: HBG low (lighter) vs HBG high (darker), cell >= 100") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 10),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 10, face = "bold"))


# R-66S RNP

genotype_order <- table_combined %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

plot_data <- table_combined %>%
  filter(treatment == "R66S-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, Genotype_group) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Cell_type, levels = cell_type_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = "stack", 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Cell Type") +
  facet_wrap(~factor(Genotype_group, levels = genotype_order)) +
  ggtitle("R-66S RNP: HBG low (lighter) vs HBG high (darker), cell >= 100") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 10),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 10, face = "bold"))


# R-66S RD

genotype_order <- table_combined %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  arrange(desc(n)) %>%
  pull(Genotype_group)

plot_data <- table_combined %>%
  filter(treatment == "R66S-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, Genotype_group) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_order)

ggplot(plot_data,
       aes(x = factor(Cell_type, levels = cell_type_order), 
           y = ratio, 
           fill = Cell_type,
           alpha = HBG_status)) +
  geom_bar(position = "stack", 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("Ratio within Cell Type") +
  xlab("Cell Type") +
  facet_wrap(~factor(Genotype_group, levels = genotype_order)) +
  ggtitle("R-66S RD: HBG low (lighter) vs HBG high (darker), cell >= 100") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 10),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        strip.text = element_text(size = 10, face = "bold"))


################ Genotype composition (ratio) by cell type and separated by HBG expression: X-axis: Genotype group vs Y-axis: Frequency by (treatment, cell type) Heatmap version #####
library(tidyverse)
library(cowplot)

cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

genotype_order <- c("homo_SCD", "HBD/SI_In", "SCD/SI_In", "HDR/SCD", 
                           "HDR/HBD", "HDR/SI_In", "SI_In/SI_In", "homo_HDR", 
                           "homo_HBD", "HBD/SI_Out", 
                           "homo_SI_In", "HDR/SI_Out", "SI_In/LD", "SCD/SI_Out", 
                           "SI_In/SI_Out", "HDR/LD", "SI_Out/SI_Out/LD", 
                           "SI_Out/LD", "homo_LD", "homo_SI_Out", "HBB-null")

table_all_genotype_by_celltype_HBG_low_labeled <- table_all_genotype_by_celltype_HBG_low %>%
  mutate(HBG_status = "HBG low")

table_all_genotype_by_celltype_HBG_high_labeled <- table_all_genotype_by_celltype_HBG_high %>%
  mutate(HBG_status = "HBG high")

table_combined <- bind_rows(
  table_all_genotype_by_celltype_HBG_low_labeled,
  table_all_genotype_by_celltype_HBG_high_labeled
)

cell_type_order <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                     "Early-OrthoE", "Mid-OrthoE",
                     "Late-OrthoE",
                     "EI-IE")

table_combined$Cell_type <- factor(table_combined$Cell_type, levels = cell_type_order)
table_combined$HBG_status <- factor(table_combined$HBG_status, levels = c("HBG low", "HBG high"))

# 
# R-02 RNP Heatmap
# 
# First filter by count >= 100
genotype_order_initial <- table_combined %>%
  filter(treatment == "R02-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  pull(Genotype_group)

# Then find genotypes that appear in all cell types
genotypes_in_all_celltypes <- table_combined %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order_initial) %>%
  distinct(Genotype_group, Cell_type) %>%
  count(Genotype_group) %>%
  filter(n == length(cell_type_order)) %>%  # Must appear in all 8 cell types
  pull(Genotype_group)

genotype_order_new <- intersect(genotype_order,genotypes_in_all_celltypes)

# Final order: filter and arrange by total count
#genotype_order <- table_combined %>%
#  filter(treatment == "R02-RNP",
#         Genotype_group %in% genotypes_in_all_celltypes) %>%
#  count(Genotype_group) %>%
#  arrange(desc(n)) %>%
#  pull(Genotype_group)

# Calculate ratios and differences
heatmap_data <- table_combined %>%
  filter(treatment == "R02-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total) %>%
  select(Cell_type, Genotype_group, HBG_status, ratio) %>%
  pivot_wider(names_from = HBG_status, values_from = ratio, values_fill = 0) %>%
  mutate(ratio_diff = `HBG high` - `HBG low`)

heatmap_data$Cell_type <- factor(heatmap_data$Cell_type, levels = cell_type_order)

ggplot(heatmap_data %>% filter(Genotype_group %in% genotype_order_new), aes(x = Cell_type, 
                         y = factor(Genotype_group, levels = rev(genotype_order_new)), 
                         fill = ratio_diff)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                       midpoint = 0,
                       labels = scales::percent_format(),
                       name = "Ratio Diff\n(High - Low)") +
  geom_text(aes(label = sprintf("%.1f%%", ratio_diff * 100)), size = 3) +
  theme_minimal() +
  xlab("Cell Type") +
  ylab("Genotype Group") +
  ggtitle("R-02 RNP: HBG Ratio Difference (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", size = 12),
        axis.text.y = element_text(face = "bold", size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10),
        panel.grid = element_blank())

# 
# R-02 RD Heatmap
# 
genotype_order_initial <- table_combined %>%
  filter(treatment == "R02-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  pull(Genotype_group)

genotypes_in_all_celltypes <- table_combined %>%
  filter(treatment == "R02-RD",
         Genotype_group %in% genotype_order_initial) %>%
  distinct(Genotype_group, Cell_type) %>%
  count(Genotype_group) %>%
  filter(n == length(cell_type_order)) %>%
  pull(Genotype_group)

genotype_order_new <- intersect(genotype_order,genotypes_in_all_celltypes)

#genotype_order <- table_combined %>%
#  filter(treatment == "R02-RD",
#         Genotype_group %in% genotypes_in_all_celltypes) %>%
#  count(Genotype_group) %>%
#  arrange(desc(n)) %>%
#  pull(Genotype_group)

heatmap_data <- table_combined %>%
  filter(treatment == "R02-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total) %>%
  select(Cell_type, Genotype_group, HBG_status, ratio) %>%
  pivot_wider(names_from = HBG_status, values_from = ratio, values_fill = 0) %>%
  mutate(ratio_diff = `HBG high` - `HBG low`)

heatmap_data$Cell_type <- factor(heatmap_data$Cell_type, levels = cell_type_order)

ggplot(heatmap_data %>% filter(Genotype_group %in% genotype_order_new), aes(x = Cell_type, 
                                                                            y = factor(Genotype_group, levels = rev(genotype_order_new)), 
                                                                            fill = ratio_diff)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                       midpoint = 0,
                       labels = scales::percent_format(),
                       name = "Ratio Diff\n(High - Low)") +
  geom_text(aes(label = sprintf("%.1f%%", ratio_diff * 100)), size = 3) +
  theme_minimal() +
  xlab("Cell Type") +
  ylab("Genotype Group") +
  ggtitle("R-02 RD: HBG Ratio Difference (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", size = 12),
        axis.text.y = element_text(face = "bold", size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10),
        panel.grid = element_blank())

# 
# R-66S RNP Heatmap
# 
genotype_order_initial <- table_combined %>%
  filter(treatment == "R66S-RNP") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  pull(Genotype_group)

genotypes_in_all_celltypes <- table_combined %>%
  filter(treatment == "R66S-RNP",
         Genotype_group %in% genotype_order_initial) %>%
  distinct(Genotype_group, Cell_type) %>%
  count(Genotype_group) %>%
  filter(n == length(cell_type_order)) %>%
  pull(Genotype_group)

#genotype_order <- table_combined %>%
#  filter(treatment == "R66S-RNP",
#         Genotype_group %in% genotypes_in_all_celltypes) %>%
#  count(Genotype_group) %>%
#  arrange(desc(n)) %>%
#  pull(Genotype_group)
genotype_order_new <- intersect(genotype_order,genotypes_in_all_celltypes)


heatmap_data <- table_combined %>%
  filter(treatment == "R66S-RNP",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total) %>%
  select(Cell_type, Genotype_group, HBG_status, ratio) %>%
  pivot_wider(names_from = HBG_status, values_from = ratio, values_fill = 0) %>%
  mutate(ratio_diff = `HBG high` - `HBG low`)

heatmap_data$Cell_type <- factor(heatmap_data$Cell_type, levels = cell_type_order)

ggplot(heatmap_data %>% filter(Genotype_group %in% genotype_order_new), aes(x = Cell_type, 
                                                                            y = factor(Genotype_group, levels = rev(genotype_order_new)), 
                                                                            fill = ratio_diff)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                       midpoint = 0,
                       labels = scales::percent_format(),
                       name = "Ratio Diff\n(High - Low)") +
  geom_text(aes(label = sprintf("%.1f%%", ratio_diff * 100)), size = 3) +
  theme_minimal() +
  xlab("Cell Type") +
  ylab("Genotype Group") +
  ggtitle("R-66S RNP: HBG Ratio Difference (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", size = 12),
        axis.text.y = element_text(face = "bold", size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10),
        panel.grid = element_blank())

# 
# R-66S RD Heatmap
# 
genotype_order_initial <- table_combined %>%
  filter(treatment == "R66S-RD") %>%
  count(Genotype_group) %>%
  filter(n >= 100) %>%
  pull(Genotype_group)

genotypes_in_all_celltypes <- table_combined %>%
  filter(treatment == "R66S-RD",
         Genotype_group %in% genotype_order_initial) %>%
  distinct(Genotype_group, Cell_type) %>%
  count(Genotype_group) %>%
  filter(n == length(cell_type_order)) %>%
  pull(Genotype_group)

#genotype_order <- table_combined %>%
#  filter(treatment == "R66S-RD",
#         Genotype_group %in% genotypes_in_all_celltypes) %>%
#  count(Genotype_group) %>%
#  arrange(desc(n)) %>%
#  pull(Genotype_group)
genotype_order_new <- intersect(genotype_order,genotypes_in_all_celltypes)


heatmap_data <- table_combined %>%
  filter(treatment == "R66S-RD",
         Genotype_group %in% genotype_order) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total) %>%
  select(Cell_type, Genotype_group, HBG_status, ratio) %>%
  pivot_wider(names_from = HBG_status, values_from = ratio, values_fill = 0) %>%
  mutate(ratio_diff = `HBG high` - `HBG low`)

heatmap_data$Cell_type <- factor(heatmap_data$Cell_type, levels = cell_type_order)

ggplot(heatmap_data %>% filter(Genotype_group %in% genotype_order_new), aes(x = Cell_type, 
                                                                            y = factor(Genotype_group, levels = rev(genotype_order_new)), 
                                                                            fill = ratio_diff)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                       midpoint = 0,
                       labels = scales::percent_format(),
                       name = "Ratio Diff\n(High - Low)") +
  geom_text(aes(label = sprintf("%.1f%%", ratio_diff * 100)), size = 3) +
  theme_minimal() +
  xlab("Cell Type") +
  ylab("Genotype Group") +
  ggtitle("R-66S RD: HBG Ratio Difference (cell >= 100)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", size = 12),
        axis.text.y = element_text(face = "bold", size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10),
        panel.grid = element_blank())
################### HBB-null% ##############
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

table_HBB_null <- table_3rd %>%
  filter(Cell_type %in% cell_type)

summary <- table_HBB_null %>%
  filter(Genotype_group == "HBB-null") %>%
  group_by(treatment, Day) %>%
  count() %>%
  ungroup() %>%
  left_join(
    table_HBB_null %>% 
      group_by(treatment, Day) %>% 
      summarise(total = n(), .groups = "drop"),
    by = c("treatment", "Day")
  ) %>%
  mutate(percentage = n / total * 100)

################## Genotype diversity ###############
# R-66S RNP
table_genotype_div_R66SRNP <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R66S-RNP") %>%
  filter(Cell_type %in% cell_type)

table_genotype_div_R66SRNP_ <- table_genotype_div_R66SRNP %>%
  group_by(Day, Genotype) %>%
  count () %>%
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-HDR",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-HBD",
                           grepl("SCD", Genotype, ignore.case = TRUE) ~ "HBB-sickle",
                           grepl("SI_In", Genotype,  ignore.case = TRUE) ~ "HBB-in frame SI",
                           grepl("SI_Out", Genotype,  ignore.case = TRUE) ~ "HBB-out of frame SI",
                           grepl("LD", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
                           grepl("LI", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
  )) %>%
  group_by(Day, Group) %>%
  drop_na(Group) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  count()



# Count for unique genotype in each sub-population
table_genotype_div_R66SRNP %>%
  group_by(Day, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  group_by(Day) %>%
  count()

# normalize to day 7
table_genotype_div_R66SRNP_ <- table_genotype_div_R66SRNP_ %>%
  mutate(perc = case_when(Day == "Day 4" ~ n*100/1230,
                          Day == "Day 7" ~ n*100/1230,
                          Day == "Day 10" ~ n*100/1230,
                          Day == "Day 13" ~ n*100/1230
  )) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  mutate(Day = factor(Day, levels=c("Day 4", "Day 7", "Day 10", "Day 13")))

table_genotype_div_R66SRNP_ <- table_genotype_div_R66SRNP_ %>%
  mutate(Order = case_when(Group == "HBB-HDR" ~ "A", 
                           Group == "HBB-HBD" ~ "B", 
                           Group == "HBB-sickle" ~ "C", 
                           Group == "HBB-in frame SI" ~ "D", 
                           Group == "HBB-out of frame SI" ~ "E", 
                           Group == "HBB-LD/LI" ~ "F",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R66SRNP_, aes(y = perc, x = Day,  alluvium = Order, stratum = Order) )+
  #geom_flow(
  #  stat = "alluvium", lode.guidance = "frontback",alpha = 1, fill = "white",
  #  color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1,aes(fill = Group)) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5, color = "white") +
  scale_fill_manual(values = c("#91D1C2","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66S-RNP_genotypes_div3.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 8,
       units = 'in')

# R-66S RD
table_genotype_div_R66SRD <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R66S-RD") %>%
  filter(Cell_type %in% cell_type)

table_genotype_div_R66SRD_ <- table_genotype_div_R66SRD %>%
  group_by(Day, Genotype) %>%
  count () %>%
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-HDR",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-HBD",
                           grepl("SCD", Genotype, ignore.case = TRUE) ~ "HBB-sickle",
                           grepl("SI_In", Genotype,  ignore.case = TRUE) ~ "HBB-in frame SI",
                           grepl("SI_Out", Genotype,  ignore.case = TRUE) ~ "HBB-out of frame SI",
                           grepl("LD", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
                           grepl("LI", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
  )) %>%
  group_by(Day, Group) %>%
  drop_na(Group) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  count()

# Count for unique genotype in each sub-population
table_genotype_div_R66SRD %>%
  group_by(Day, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  group_by(Day) %>%
  count()

# normalize to day 7
table_genotype_div_R66SRD_ <- table_genotype_div_R66SRD_ %>%
  mutate(perc = case_when(Day == "Day 4" ~ n*100/759,
                          Day == "Day 7" ~ n*100/759,
                          Day == "Day 10" ~ n*100/759,
                          Day == "Day 13" ~ n*100/759
  )) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  mutate(Day = factor(Day, levels=c("Day 4", "Day 7", "Day 10", "Day 13")))

table_genotype_div_R66SRD_ <- table_genotype_div_R66SRD_ %>%
  mutate(Order = case_when(Group == "HBB-HDR" ~ "A", 
                           Group == "HBB-HBD" ~ "B", 
                           Group == "HBB-sickle" ~ "C", 
                           Group == "HBB-in frame SI" ~ "D", 
                           Group == "HBB-out of frame SI" ~ "E", 
                           Group == "HBB-LD/LI" ~ "F",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R66SRD_, aes(y = perc, x = Day, fill = Group, alluvium = Order, stratum = Order) )+
  #geom_flow(
  #  stat = "alluvium", lode.guidance = "frontback",alpha = .2,
  #  color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5, color = "white") +
  scale_fill_manual(values = c("#91D1C2","#B09C85","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66S-RD_genotypes_div3.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 8,
       units = 'in')

# R-02 RNP
table_genotype_div_R02RNP <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R02-RNP") %>%
  filter(Cell_type %in% cell_type)

table_genotype_div_R02RNP_ <- table_genotype_div_R02RNP %>%
  group_by(Day, Genotype) %>%
  count () %>%
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-HDR",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-HBD",
                           grepl("SCD", Genotype, ignore.case = TRUE) ~ "HBB-sickle",
                           grepl("SI_In", Genotype,  ignore.case = TRUE) ~ "HBB-in frame SI",
                           grepl("SI_Out", Genotype,  ignore.case = TRUE) ~ "HBB-out of frame SI",
                           grepl("LD", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
                           grepl("LI", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
  )) %>%
  group_by(Day, Group) %>%
  drop_na(Group) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  count()

# Count for unique genotype in each sub-population
table_genotype_div_R02RNP %>%
  group_by(Day, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  group_by(Day) %>%
  count()

# normalize to day 7
table_genotype_div_R02RNP_ <- table_genotype_div_R02RNP_ %>%
  mutate(perc = case_when(Day == "Day 4" ~ n*100/832,
                          Day == "Day 7" ~ n*100/832,
                          Day == "Day 10" ~ n*100/832,
                          Day == "Day 13" ~ n*100/832
  )) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  mutate(Day = factor(Day, levels=c("Day 4", "Day 7", "Day 10", "Day 13")))

table_genotype_div_R02RNP_ <- table_genotype_div_R02RNP_ %>%
  mutate(Order = case_when(Group == "HBB-HDR" ~ "A", 
                           Group == "HBB-HBD" ~ "B", 
                           Group == "HBB-sickle" ~ "C", 
                           Group == "HBB-in frame SI" ~ "D", 
                           Group == "HBB-out of frame SI" ~ "E", 
                           Group == "HBB-LD/LI" ~ "F",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R02RNP_, aes(y = perc, x = Day, fill = Group, alluvium = Order, stratum = Order) )+
  #geom_flow(
  #  stat = "alluvium", lode.guidance = "frontback",alpha = .2,
  #  color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5, color = "white") +
  scale_fill_manual(values = c("#91D1C2","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02-RNP_genotypes_div3.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 8,
       units = 'in')

# R-02 RD
table_genotype_div_R02RD <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R02-RD") %>%
  filter(Cell_type %in% cell_type)

table_genotype_div_R02RD_ <- table_genotype_div_R02RD %>%
  group_by(Day, Genotype) %>%
  count () %>%
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-HDR",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-HBD",
                           grepl("SCD", Genotype, ignore.case = TRUE) ~ "HBB-sickle",
                           grepl("SI_In", Genotype,  ignore.case = TRUE) ~ "HBB-in frame SI",
                           grepl("SI_Out", Genotype,  ignore.case = TRUE) ~ "HBB-out of frame SI",
                           grepl("LD", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
                           grepl("LI", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
  )) %>%
  group_by(Day, Group) %>%
  drop_na(Group) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  count()

# Count for unique genotype in each sub-population
table_genotype_div_R02RD %>%
  group_by(Day, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  group_by(Day) %>%
  count()

# normalize to day 7
table_genotype_div_R02RD_ <- table_genotype_div_R02RD_ %>%
  mutate(perc = case_when(Day == "Day 4" ~ n*100/702,
                          Day == "Day 7" ~ n*100/702,
                          Day == "Day 10" ~ n*100/702,
                          Day == "Day 13" ~ n*100/702
  )) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  mutate(Day = factor(Day, levels=c("Day 4", "Day 7", "Day 10", "Day 13")))

table_genotype_div_R02RD_ <- table_genotype_div_R02RD_ %>%
  mutate(Order = case_when(Group == "HBB-HDR" ~ "A", 
                           Group == "HBB-HBD" ~ "B", 
                           Group == "HBB-sickle" ~ "C", 
                           Group == "HBB-in frame SI" ~ "D", 
                           Group == "HBB-out of frame SI" ~ "E", 
                           Group == "HBB-LD/LI" ~ "F",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R02RD_, aes(y = perc, x = Day, fill = Group, alluvium = Order, stratum = Order) )+
  #geom_flow(
  #  stat = "alluvium", lode.guidance = "frontback",alpha = .2,
  #  color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5, color = "white") +
  scale_fill_manual(values = c("#91D1C2","#B09C85","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02-RD_genotypes_div3.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 8,
       units = 'in')


table_all_genotype %>%
  filter(treatment %in% c("R02-RNP", "R02-RD")) %>%
  group_by(Genotype) %>%
  count()

################## Genotype diversity not-normalize to day 7 ###############
# R-66S RNP
table_genotype_div_R66SRNP <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R66S-RNP") %>%
  filter(Cell_type %in% cell_type)

table_genotype_div_R66SRNP_ <- table_genotype_div_R66SRNP %>%
  group_by(Day, Genotype) %>%
  count () %>%
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-HDR",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-HBD",
                           grepl("SCD", Genotype, ignore.case = TRUE) ~ "HBB-sickle",
                           grepl("SI_In", Genotype,  ignore.case = TRUE) ~ "HBB-in frame SI",
                           grepl("SI_Out", Genotype,  ignore.case = TRUE) ~ "HBB-out of frame SI",
                           grepl("LD", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
                           grepl("LI", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
  )) %>%
  group_by(Day, Group) %>%
  drop_na(Group) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  count()



# Count for unique genotype in each sub-population
table_genotype_div_R66SRNP %>%
  group_by(Day, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  filter(Genotype != "NULL/NULL") %>%
  group_by(Day) %>%
  count()



# normalize to day 7
table_genotype_div_R66SRNP_ <- table_genotype_div_R66SRNP_ %>%
  mutate(perc = case_when(Day == "Day 4" ~ n,
                          Day == "Day 7" ~ n,
                          Day == "Day 10" ~ n,
                          Day == "Day 13" ~ n
  )) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  mutate(Day = factor(Day, levels=c("Day 4", "Day 7", "Day 10", "Day 13")))

table_genotype_div_R66SRNP_ <- table_genotype_div_R66SRNP_ %>%
  mutate(Order = case_when(Group == "HBB-HDR" ~ "A", 
                           Group == "HBB-HBD" ~ "B", 
                           Group == "HBB-sickle" ~ "C", 
                           Group == "HBB-in frame SI" ~ "D", 
                           Group == "HBB-out of frame SI" ~ "E", 
                           Group == "HBB-LD/LI" ~ "F",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R66SRNP_, aes(y = perc, x = Day,  alluvium = Order, stratum = Order) )+
  #geom_flow(
  #  stat = "alluvium", lode.guidance = "frontback",alpha = 1, fill = "white",
  #  color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1,aes(fill = Group)) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5, color = "white") +
  scale_fill_manual(values = c("#91D1C2","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  ylim(0,1250) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66S-RNP_genotypes_div4_1.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 8,
       units = 'in')

# R-66S RD
table_genotype_div_R66SRD <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R66S-RD") %>%
  filter(Cell_type %in% cell_type)

table_genotype_div_R66SRD_ <- table_genotype_div_R66SRD %>%
  group_by(Day, Genotype) %>%
  count () %>%
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-HDR",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-HBD",
                           grepl("SCD", Genotype, ignore.case = TRUE) ~ "HBB-sickle",
                           grepl("SI_In", Genotype,  ignore.case = TRUE) ~ "HBB-in frame SI",
                           grepl("SI_Out", Genotype,  ignore.case = TRUE) ~ "HBB-out of frame SI",
                           grepl("LD", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
                           grepl("LI", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
  )) %>%
  group_by(Day, Group) %>%
  drop_na(Group) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  count()

# Count for unique genotype in each sub-population
table_genotype_div_R66SRD %>%
  group_by(Day, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  group_by(Day) %>%
  count()

# normalize to day 7
table_genotype_div_R66SRD_ <- table_genotype_div_R66SRD_ %>%
  mutate(perc = case_when(Day == "Day 4" ~ n,
                          Day == "Day 7" ~ n,
                          Day == "Day 10" ~ n,
                          Day == "Day 13" ~ n
  )) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  mutate(Day = factor(Day, levels=c("Day 4", "Day 7", "Day 10", "Day 13")))

table_genotype_div_R66SRD_ <- table_genotype_div_R66SRD_ %>%
  mutate(Order = case_when(Group == "HBB-HDR" ~ "A", 
                           Group == "HBB-HBD" ~ "B", 
                           Group == "HBB-sickle" ~ "C", 
                           Group == "HBB-in frame SI" ~ "D", 
                           Group == "HBB-out of frame SI" ~ "E", 
                           Group == "HBB-LD/LI" ~ "F",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R66SRD_, aes(y = perc, x = Day, fill = Group, alluvium = Order, stratum = Order) )+
  #geom_flow(
  #  stat = "alluvium", lode.guidance = "frontback",alpha = .2,
  #  color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5, color = "black") +
  scale_fill_manual(values = c("#91D1C2","#B09C85","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  ylim(0,1250) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66S-RD_genotypes_div4_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 8,
       units = 'in')

# R-02 RNP
table_genotype_div_R02RNP <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R02-RNP") %>%
  filter(Cell_type %in% cell_type)

table_genotype_div_R02RNP_ <- table_genotype_div_R02RNP %>%
  group_by(Day, Genotype) %>%
  count () %>%
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-HDR",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-HBD",
                           grepl("SCD", Genotype, ignore.case = TRUE) ~ "HBB-sickle",
                           grepl("SI_In", Genotype,  ignore.case = TRUE) ~ "HBB-in frame SI",
                           grepl("SI_Out", Genotype,  ignore.case = TRUE) ~ "HBB-out of frame SI",
                           grepl("LD", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
                           grepl("LI", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
  )) %>%
  group_by(Day, Group) %>%
  drop_na(Group) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  count()

# Count for unique genotype in each sub-population
table_genotype_div_R02RNP %>%
  group_by(Day, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  group_by(Day) %>%
  count()

# normalize to day 7
table_genotype_div_R02RNP_ <- table_genotype_div_R02RNP_ %>%
  mutate(perc = case_when(Day == "Day 4" ~ n,
                          Day == "Day 7" ~ n,
                          Day == "Day 10" ~ n,
                          Day == "Day 13" ~ n
  )) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  mutate(Day = factor(Day, levels=c("Day 4", "Day 7", "Day 10", "Day 13")))

table_genotype_div_R02RNP_ <- table_genotype_div_R02RNP_ %>%
  mutate(Order = case_when(Group == "HBB-HDR" ~ "A", 
                           Group == "HBB-HBD" ~ "B", 
                           Group == "HBB-sickle" ~ "C", 
                           Group == "HBB-in frame SI" ~ "D", 
                           Group == "HBB-out of frame SI" ~ "E", 
                           Group == "HBB-LD/LI" ~ "F",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R02RNP_, aes(y = perc, x = Day, fill = Group, alluvium = Order, stratum = Order) )+
  #geom_flow(
  #  stat = "alluvium", lode.guidance = "frontback",alpha = .2,
  #  color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5, color = "black") +
  scale_fill_manual(values = c("#91D1C2","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  ylim(0,1250) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02-RNP_genotypes_div4_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 8,
       units = 'in')

# R-02 RD
table_genotype_div_R02RD <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R02-RD") %>%
  filter(Cell_type %in% cell_type)

table_genotype_div_R02RD_ <- table_genotype_div_R02RD %>%
  group_by(Day, Genotype) %>%
  count () %>%
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-HDR",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-HBD",
                           grepl("SCD", Genotype, ignore.case = TRUE) ~ "HBB-sickle",
                           grepl("SI_In", Genotype,  ignore.case = TRUE) ~ "HBB-in frame SI",
                           grepl("SI_Out", Genotype,  ignore.case = TRUE) ~ "HBB-out of frame SI",
                           grepl("LD", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
                           grepl("LI", Genotype,  ignore.case = TRUE) ~ "HBB-LD/LI",
  )) %>%
  group_by(Day, Group) %>%
  drop_na(Group) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  count()

# Count for unique genotype in each sub-population
table_genotype_div_R02RD %>%
  group_by(Day, Genotype) %>%
  count () %>%
  filter(Genotype != "multi") %>%
  filter(Genotype != "HBB-null") %>%
  filter(Genotype != "Too_few_reads") %>%
  group_by(Day) %>%
  count()

# normalize to day 7
table_genotype_div_R02RD_ <- table_genotype_div_R02RD_ %>%
  mutate(perc = case_when(Day == "Day 4" ~ n,
                          Day == "Day 7" ~ n,
                          Day == "Day 10" ~ n,
                          Day == "Day 13" ~ n
  )) %>%
  arrange(match(Day, c("Day 4", "Day 7", "Day 10", "Day 13"))) %>%
  mutate(Day = factor(Day, levels=c("Day 4", "Day 7", "Day 10", "Day 13")))

table_genotype_div_R02RD_ <- table_genotype_div_R02RD_ %>%
  mutate(Order = case_when(Group == "HBB-HDR" ~ "A", 
                           Group == "HBB-HBD" ~ "B", 
                           Group == "HBB-sickle" ~ "C", 
                           Group == "HBB-in frame SI" ~ "D", 
                           Group == "HBB-out of frame SI" ~ "E", 
                           Group == "HBB-LD/LI" ~ "F",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R02RD_, aes(y = perc, x = Day, fill = Group, alluvium = Order, stratum = Order) )+
  #geom_flow(
  #  stat = "alluvium", lode.guidance = "frontback",alpha = .2,
  #  color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5, color = "white") +
  scale_fill_manual(values = c("#91D1C2","#B09C85","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  ylim(0,1250) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02-RD_genotypes_div4_2.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 8,
       units = 'in')


table_all_genotype %>%
  filter(treatment %in% c("R02-RNP", "R02-RD")) %>%
  group_by(Genotype) %>%
  count()


################# Globin count ratio ############
mean_table <- table_3rd %>%
  group_by(treatment, Genotype_group) %>%
  filter(n() > 50)

mean_table <- mean_table %>% 
  group_by(treatment, Genotype_group) %>%
  summarise(HBB_mean = mean(HBB), 
         HBD_mean = mean(HBD), 
         HBG1_mean = mean(HBG1),
         HBG2_mean = mean(HBG2),
         HBA1_mean = mean(HBA1),
         HBA2_mean = mean(HBA2),
         n = n()) %>%
  mutate(HBB_ratio = HBB_mean/(HBB_mean + HBD_mean + HBG1_mean + HBG2_mean + HBA1_mean + HBA2_mean),
         HBD_ratio = HBD_mean/(HBB_mean + HBD_mean + HBG1_mean + HBG2_mean + HBA1_mean + HBA2_mean),
         HBG1_ratio = HBG1_mean/(HBB_mean + HBD_mean + HBG1_mean + HBG2_mean + HBA1_mean + HBA2_mean),
         HBG2_ratio = HBG2_mean/(HBB_mean + HBD_mean + HBG1_mean + HBG2_mean + HBA1_mean + HBA2_mean),
         HBA1_ratio = HBA1_mean/(HBB_mean + HBD_mean + HBG1_mean + HBG2_mean + HBA1_mean + HBA2_mean),
         HBA2_ratio = HBA2_mean/(HBB_mean + HBD_mean + HBG1_mean + HBG2_mean + HBA1_mean + HBA2_mean)) %>%
  arrange(treatment,desc(HBB_mean))

write.table(mean_table, file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240503_avg_globin_by_treatment.csv', sep = ',')


table_late_orthoE <- table_3rd %>%
  filter(Cell_type == "Late-OrthoE") %>%
  filter(treatment != "UT")

table_late_orthoE_R66S <- table_late_orthoE %>%
  filter(treatment %in% c("R66S-RNP", "R66S-RD")) %>%
  group_by(seurat_clusters, Genotype_group) %>%
  summarise(n = n()) %>%
  group_by(seurat_clusters) %>%
  mutate(Genotype_ratio = n/sum(n)) %>%
  arrange(seurat_clusters, desc(Genotype_ratio))


table_late_orthoE_R02 <- table_late_orthoE %>%
  filter(treatment %in% c("R02-RNP", "R02-RD")) %>%
  group_by(seurat_clusters, Genotype_group) %>%
  summarise(n = n()) %>%
  group_by(seurat_clusters) %>%
  mutate(Genotype_ratio = n/sum(n)) %>%
  arrange(seurat_clusters, desc(Genotype_ratio))
  
write.table(table_late_orthoE_R66S, file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240503_late-orthoE_genotype_composition_R-66S.csv', sep = ',')
write.table(table_late_orthoE_R02, file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240503_late-orthoE_genotype_composition_R-02.csv', sep = ',')

############## INTEGRATED WITH OTHER GENES #############
table_oGens <- read.csv(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240515_interested_genes.csv', header = TRUE)

table_oGens <- table_oGens %>%
  mutate(X = row.names(table_oGens))

table_merged <- merge(table_3rd, table_oGens, by = 'X')

table_merged <- table_merged %>%
  mutate(Normalized_AHSP = log(AHSP/nCount_RNA*10000+1)) %>% # X
  mutate(Normalized_BCL11A = log(BCL11A/nCount_RNA*10000+1)) %>% # X
  mutate(Normalized_HSPA1A = log(HSPA1A/nCount_RNA*10000+1)) %>%
  mutate(Normalized_HSP90AB1 = log(HSP90AB1/nCount_RNA*10000+1)) %>%
  mutate(Normalized_HSP90AA1 = log(HSP90AA1/nCount_RNA*10000+1)) %>%
  mutate(Normalized_KLF1 = log(KLF1/nCount_RNA*10000+1)) %>% # X
  mutate(Normalized_GDF15 = log(GDF15/nCount_RNA*10000+1)) # X

# subset(table_merged, subset = treatment == 'R66S-RNP')

table_merged_subset <- subset(table_merged, Cell_type %in% cell_type)

ggplot(subset(table_merged_subset, subset = treatment == 'R66S-RNP'), aes(x=A2B_Ratio, y=Normalized_HSP90AB1)) + 
    geom_point(size = 1, shape = 1) +
    geom_smooth() +
    xlim(0.35,5)+
    ylim(0.01,4) +
    theme_bw() + 
    facet_wrap('Cell_type') + 
    #stat_poly_line() +
    stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n")),color="black") +
    theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust=1,face ="bold", color = "black"),
          axis.text.y = element_text(face ="bold", color = "black"),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())

ggplot(table_merged, aes(x=treatment, y=Normalized_BCL11A)) + 
  geom_boxplot(size = 1) +
  theme_bw() + 
  facet_wrap('Cell_type') + 
  stat_poly_line() +
  stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n")),color="black") +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


############ HBB-null, HBD-null and HBG ############
#Colors <- c("#C18504","#FC41C1","#6BA205","#17B555" ,"#F45E5A","#B85EFF", "#18B3B7","#1395FF" )
table_subset1 <- table_3rd %>%
 # filter(treatment != "UT") %>%
  filter(HBB < 50) %>%
  filter(HBD < 5)

ggplot(table_subset1, aes(x= treatment, y= A2B_Ratio, color=treatment)) + 
  geom_violin(size = 1) +
  geom_jitter() +
  #ylim(-2,2) +
  theme_bw()


table_subset2 <- table_3rd %>%
  #filter(treatment != "UT") %>%
  filter(HBB < 50) %>%
  filter(HBD > 5)

ggplot(table_subset2, aes(x= treatment, y= A2B_Ratio, color=treatment)) + 
  geom_violin(size = 1) +
  geom_jitter() +
  #ylim(-2,2) +
  theme_bw()


table_subset <- table_3rd %>%
  filter(treatment != "UT") %>%
  filter(HBB < 100) %>%
  filter(A2B_Ratio != Inf) %>%
  filter(A2B_Ratio != -Inf) %>%
  mutate(HBD_group = case_when(HBD < 5 ~ "HBD_low",
                               HBD >= 5 ~ "HBD_high")) %>%
  drop_na(HBD_group)

mean_ratios <- table_subset %>%
  group_by(HBD_group) %>%
  summarise(mean_ratio = mean(HBG)) 


table_subset <- table_3rd %>%
  filter(Cell_type == "EI-IE") %>%
  summarise(mean_ratio = mean(A2B_Ratio)) 


ggplot(table_subset, aes(x=HBG, y=HBG, color=Cell_type)) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm, aes(fill = Cell_type)) + 
  theme_bw() +
  #scale_color_manual(values = Colors) + 
  xlim(0,1000) + 
  ylim(0,4000) + 
  stat_poly_line() +
  stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n")),color="black") +
  #ggtitle("UT") +
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE","Mid-OrthoE","Late-OrthoE","EI-IE")), 
             nrow = 2,
             ncol = 4)



ggplot(table_subset, aes(x =HBD_group,y=Normalized_A2B_Ratio)) + 
  geom_violin(size = 1) +
  geom_jitter() + 
  theme_bw() +


# 3D plotting
library(plotly)

table_subset <- table_3rd %>%
  filter(Genotype_group == "HBB-null") %>%
  #filter(treatment == "UT") %>%
  filter(Cell_type %in% c("ProE","BasoE","Early-PolyE","Late-PolyE"))

plot_ly(table_subset, 
        x=table_subset$Normalized_HBB, 
        y=table_subset$Normalized_HBD, 
        z=table_subset$A2B_Ratio, 
        type="scatter3d", 
        mode="markers",
        color = table_subset$treatment)

########### Genotype overlap ###########
# unique genotypes 
# R-02 RNP 1715
# R-02 RD 1399
# R-66S RNP 2705
# R-66S RD 1345

#table_3rd_genotyping_matrix <- read.csv("/Users/mingmingcao/DesktopscRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240805_data_all_metadata_genotyped_annotated_wUT5.csv")

table_all_genotype

summary <- table_all_genotype %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype != "Too_few_reads" & Genotype != "NULL/NULL" & Genotype != "multi" & Genotype != "HBB-null") %>%
  group_by(treatment, Day, Genotype) %>%
  summarise(count = n())
  
set_list <- list(R02_RNP_Day4 = summary[summary$treatment == "R02-RNP" & summary$Day == "Day 4",]$Genotype, 
                 R02_RNP_Day7 = summary[summary$treatment == "R02-RNP" & summary$Day == "Day 7",]$Genotype,
                 R02_RNP_Day10 = summary[summary$treatment == "R02-RNP" & summary$Day == "Day 10",]$Genotype,
                 R02_RNP_Day13 = summary[summary$treatment == "R02-RNP" & summary$Day == "Day 13",]$Genotype)

overlap_all <- Reduce(intersect, set_list)
sum(subset(summary, subset = (Genotype %in% overlap_all) & (treatment == "R02-RNP"))$count)/sum(subset(summary, subset = treatment == "R02-RNP")$count)
# 0.7942616
# in erythroid only, 0.7939286

summary_ <- table_all_genotype %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype != "Too_few_reads" & Genotype != "NULL/NULL" & Genotype != "multi" & Genotype != "HBB-null") %>%
  group_by(treatment, Genotype) %>%
  summarise(count = n())

subset(summary_, subset = (Genotype %in% overlap_all) & (treatment == "R02-RNP"))



ggVennDiagram(set_list,label_alpha = 0, category.names = "")  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

ggsave(file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02_RNP_genotype_overlap_erythroid.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 6,
       units = 'in')

set_list <- list(R02_RD_Day4 = summary[summary$treatment == "R02-RD" & summary$Day == "Day 4",]$Genotype, 
                 R02_RD_Day7 = summary[summary$treatment == "R02-RD" & summary$Day == "Day 7",]$Genotype,
                 R02_RD_Day10 = summary[summary$treatment == "R02-RD" & summary$Day == "Day 10",]$Genotype,
                 R02_RD_Day13 = summary[summary$treatment == "R02-RD" & summary$Day == "Day 13",]$Genotype)

overlap_all <- Reduce(intersect, set_list)
sum(subset(summary, subset = (Genotype %in% overlap_all) & (treatment == "R02-RD"))$count)/sum(subset(summary, subset = treatment == "R02-RD")$count)
# 0.8249439
# in erythroid only, 0.8247415

summary_ <- table_all_genotype %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype != "Too_few_reads" & Genotype != "NULL/NULL" & Genotype != "multi" & Genotype != "HBB-null") %>%
  group_by(treatment, Genotype) %>%
  summarise(count = n())

subset(summary_, subset = (Genotype %in% overlap_all) & (treatment == "R02-RD"))




ggVennDiagram(set_list,label_alpha = 0, category.names = "")  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

ggsave(file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02_RD_genotype_overlap_erythroid.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 6,
       units = 'in')

set_list <- list(R66S_RNP_Day4 = summary[summary$treatment == "R66S-RNP" & summary$Day == "Day 4",]$Genotype, 
                 R66S_RNP_Day7 = summary[summary$treatment == "R66S-RNP" & summary$Day == "Day 7",]$Genotype,
                 R66S_RNP_Day10 = summary[summary$treatment == "R66S-RNP" & summary$Day == "Day 10",]$Genotype,
                 R66S_RNP_Day13 = summary[summary$treatment == "R66S-RNP" & summary$Day == "Day 13",]$Genotype)

overlap_all <- Reduce(intersect, set_list)
sum(subset(summary, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RNP"))$count)/sum(subset(summary, subset = treatment == "R66S-RNP")$count)
# 0.6412287
# in erythroid 0.6404377

summary_ <- table_all_genotype %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype != "Too_few_reads" & Genotype != "NULL/NULL" & Genotype != "multi" & Genotype != "HBB-null") %>%
  group_by(treatment, Genotype) %>%
  summarise(count = n())

subset(summary_, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RNP"))



ggVennDiagram(set_list,label_alpha = 0, category.names = "")  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

ggsave(file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66S_RNP_genotype_overlap_erythroid.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 6,
       units = 'in')

set_list <- list(R66S_RD_Day4 = summary[summary$treatment == "R66S-RD" & summary$Day == "Day 4",]$Genotype, 
                 R66S_RD_Day7 = summary[summary$treatment == "R66S-RD" & summary$Day == "Day 7",]$Genotype,
                 R66S_RD_Day10 = summary[summary$treatment == "R66S-RD" & summary$Day == "Day 10",]$Genotype,
                 R66S_RD_Day13 = summary[summary$treatment == "R66S-RD" & summary$Day == "Day 13",]$Genotype)

overlap_all <- Reduce(intersect, set_list)
sum(subset(summary, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RD"))$count)/sum(subset(summary, subset = treatment == "R66S-RD")$count)
# 0.7832027
# 0.7814177

summary_ <- table_all_genotype %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype != "Too_few_reads" & Genotype != "NULL/NULL" & Genotype != "multi" & Genotype != "HBB-null") %>%
  group_by(treatment, Genotype) %>%
  summarise(count = n())

subset(summary_, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RD"))



ggVennDiagram(set_list,label_alpha = 0, category.names = "")  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

ggsave(file = '/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66S_RD_genotype_overlap_erythroid.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 6,
       units = 'in')


######################################## Unique genotype by stage between HBG low and high ###################

merged_cell_type = c("ProE", "BasoE", "PolyE", "OrthoE","EI-IE")

table_3rd_HBG_low <- table_3rd %>%
  filter(Normalized_HBG <= 2)

table_3rd_HBG_high <- table_3rd %>%
  filter(Normalized_HBG > 2)

table_3rd_HBG_low$Cell_type[table_3rd_HBG_low$Cell_type == "Early-PolyE"] <- "PolyE"
table_3rd_HBG_low$Cell_type[table_3rd_HBG_low$Cell_type == "Late-PolyE"] <- "PolyE"
table_3rd_HBG_low$Cell_type[table_3rd_HBG_low$Cell_type == "Early-OrthoE"] <- "OrthoE"
table_3rd_HBG_low$Cell_type[table_3rd_HBG_low$Cell_type == "Mid-OrthoE"] <- "OrthoE"
table_3rd_HBG_low$Cell_type[table_3rd_HBG_low$Cell_type == "Late-OrthoE"] <- "OrthoE"

table_3rd_HBG_high$Cell_type[table_3rd_HBG_high$Cell_type == "Early-PolyE"] <- "PolyE"
table_3rd_HBG_high$Cell_type[table_3rd_HBG_high$Cell_type == "Late-PolyE"] <- "PolyE"
table_3rd_HBG_high$Cell_type[table_3rd_HBG_high$Cell_type == "Early-OrthoE"] <- "OrthoE"
table_3rd_HBG_high$Cell_type[table_3rd_HBG_high$Cell_type == "Mid-OrthoE"] <- "OrthoE"
table_3rd_HBG_high$Cell_type[table_3rd_HBG_high$Cell_type == "Late-OrthoE"] <- "OrthoE"


summary_HBG_low <- table_3rd_HBG_low %>%
  filter(Cell_type %in% merged_cell_type) %>%
  filter(Genotype != "Too_few_reads" & Genotype != "NULL/NULL" & Genotype != "multi" & Genotype != "HBB-null") %>%
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n())


summary_HBG_high <- table_3rd_HBG_high %>%
  filter(Cell_type %in% merged_cell_type) %>%
  filter(Genotype != "Too_few_reads" & Genotype != "NULL/NULL" & Genotype != "multi" & Genotype != "HBB-null") %>%
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n())

## R-02 RNP

set_list_HBG_low <- list(R02_RNP_ProE = summary_HBG_low[summary_HBG_low$treatment == "R02-RNP" & summary_HBG_low$Cell_type == "ProE",]$Genotype, 
                 R02_RNP_BasoE = summary_HBG_low[summary_HBG_low$treatment == "R02-RNP" & summary_HBG_low$Cell_type == "BasoE",]$Genotype,
                 R02_RNP_PolyE = summary_HBG_low[summary_HBG_low$treatment == "R02-RNP" & summary_HBG_low$Cell_type == "PolyE",]$Genotype,
                 R02_RNP_OrthoE = summary_HBG_low[summary_HBG_low$treatment == "R02-RNP" & summary_HBG_low$Cell_type == "OrthoE",]$Genotype,
                 R02_RNP_EIIE = summary_HBG_low[summary_HBG_low$treatment == "R02-RNP" & summary_HBG_low$Cell_type == "EI-IE",]$Genotype)


ggVennDiagram(set_list_HBG_low,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_low)
sum(subset(summary_HBG_low, subset = (Genotype %in% overlap_all) & (treatment == "R02-RNP"))$count)/sum(subset(summary_HBG_low, subset = treatment == "R02-RNP")$count)
# 0.6231988

set_list_HBG_high <- list(R02_RNP_ProE = summary_HBG_high[summary_HBG_high$treatment == "R02-RNP" & summary_HBG_high$Cell_type == "ProE",]$Genotype, 
                         R02_RNP_BasoE = summary_HBG_high[summary_HBG_high$treatment == "R02-RNP" & summary_HBG_high$Cell_type == "BasoE",]$Genotype,
                         R02_RNP_PolyE = summary_HBG_high[summary_HBG_high$treatment == "R02-RNP" & summary_HBG_high$Cell_type == "PolyE",]$Genotype,
                         R02_RNP_OrthoE = summary_HBG_high[summary_HBG_high$treatment == "R02-RNP" & summary_HBG_high$Cell_type == "OrthoE",]$Genotype,
                         R02_RNP_EIIE = summary_HBG_high[summary_HBG_high$treatment == "R02-RNP" & summary_HBG_high$Cell_type == "EI-IE",]$Genotype)


ggVennDiagram(set_list_HBG_high,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_high)
sum(subset(summary_HBG_high, subset = (Genotype %in% overlap_all) & (treatment == "R02-RNP"))$count)/sum(subset(summary_HBG_high, subset = treatment == "R02-RNP")$count)
# 0.6454231



## R-02 RD

set_list_HBG_low <- list(R02_RD_ProE = summary_HBG_low[summary_HBG_low$treatment == "R02-RD" & summary_HBG_low$Cell_type == "ProE",]$Genotype, 
                         R02_RD_BasoE = summary_HBG_low[summary_HBG_low$treatment == "R02-RD" & summary_HBG_low$Cell_type == "BasoE",]$Genotype,
                         R02_RD_PolyE = summary_HBG_low[summary_HBG_low$treatment == "R02-RD" & summary_HBG_low$Cell_type == "PolyE",]$Genotype,
                         R02_RD_OrthoE = summary_HBG_low[summary_HBG_low$treatment == "R02-RD" & summary_HBG_low$Cell_type == "OrthoE",]$Genotype,
                         R02_RD_EIIE = summary_HBG_low[summary_HBG_low$treatment == "R02-RD" & summary_HBG_low$Cell_type == "EI-IE",]$Genotype)


ggVennDiagram(set_list_HBG_low,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_low)
sum(subset(summary_HBG_low, subset = (Genotype %in% overlap_all) & (treatment == "R02-RD"))$count)/sum(subset(summary_HBG_low, subset = treatment == "R02-RD")$count)
# 0.6463371

set_list_HBG_high <- list(R02_RD_ProE = summary_HBG_high[summary_HBG_high$treatment == "R02-RD" & summary_HBG_high$Cell_type == "ProE",]$Genotype, 
                          R02_RD_BasoE = summary_HBG_high[summary_HBG_high$treatment == "R02-RD" & summary_HBG_high$Cell_type == "BasoE",]$Genotype,
                          R02_RD_PolyE = summary_HBG_high[summary_HBG_high$treatment == "R02-RD" & summary_HBG_high$Cell_type == "PolyE",]$Genotype,
                          R02_RD_OrthoE = summary_HBG_high[summary_HBG_high$treatment == "R02-RD" & summary_HBG_high$Cell_type == "OrthoE",]$Genotype,
                          R02_RD_EIIE = summary_HBG_high[summary_HBG_high$treatment == "R02-RD" & summary_HBG_high$Cell_type == "EI-IE",]$Genotype)


ggVennDiagram(set_list_HBG_high,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_high)
sum(subset(summary_HBG_high, subset = (Genotype %in% overlap_all) & (treatment == "R02-RD"))$count)/sum(subset(summary_HBG_high, subset = treatment == "R02-RD")$count)
# 0.5549852



## R-66S RNP

set_list_HBG_low <- list(R66S_RNP_ProE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RNP" & summary_HBG_low$Cell_type == "ProE",]$Genotype, 
                         R66S_RNP_BasoE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RNP" & summary_HBG_low$Cell_type == "BasoE",]$Genotype,
                         R66S_RNP_PolyE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RNP" & summary_HBG_low$Cell_type == "PolyE",]$Genotype,
                         R66S_RNP_OrthoE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RNP" & summary_HBG_low$Cell_type == "OrthoE",]$Genotype,
                         R66S_RNP_EIIE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RNP" & summary_HBG_low$Cell_type == "EI-IE",]$Genotype)


ggVennDiagram(set_list_HBG_low,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_low)
sum(subset(summary_HBG_low, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RNP"))$count)/sum(subset(summary_HBG_low, subset = treatment == "R66S-RNP")$count)
# 0.3178466

set_list_HBG_high <- list(R66S_RNP_ProE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RNP" & summary_HBG_high$Cell_type == "ProE",]$Genotype, 
                          R66S_RNP_BasoE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RNP" & summary_HBG_high$Cell_type == "BasoE",]$Genotype,
                          R66S_RNP_PolyE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RNP" & summary_HBG_high$Cell_type == "PolyE",]$Genotype,
                          R66S_RNP_OrthoE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RNP" & summary_HBG_high$Cell_type == "OrthoE",]$Genotype,
                          R66S_RNP_EIIE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RNP" & summary_HBG_high$Cell_type == "EI-IE",]$Genotype)


ggVennDiagram(set_list_HBG_high,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")
  
  overlap_all <- Reduce(intersect, set_list_HBG_high)
sum(subset(summary_HBG_high, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RNP"))$count)/sum(subset(summary_HBG_high, subset = treatment == "R66S-RNP")$count)
# 0.4114493



## R-66S RD

set_list_HBG_low <- list(R66S_RD_ProE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RD" & summary_HBG_low$Cell_type == "ProE",]$Genotype, 
                         R66S_RD_BasoE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RD" & summary_HBG_low$Cell_type == "BasoE",]$Genotype,
                         R66S_RD_PolyE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RD" & summary_HBG_low$Cell_type == "PolyE",]$Genotype,
                         R66S_RD_OrthoE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RD" & summary_HBG_low$Cell_type == "OrthoE",]$Genotype,
                         R66S_RD_EIIE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RD" & summary_HBG_low$Cell_type == "EI-IE",]$Genotype)


ggVennDiagram(set_list_HBG_low,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_low)
sum(subset(summary_HBG_low, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RD"))$count)/sum(subset(summary_HBG_low, subset = treatment == "R66S-RD")$count)
# 0.5522063

set_list_HBG_high <- list(R66S_RD_ProE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RD" & summary_HBG_high$Cell_type == "ProE",]$Genotype, 
                          R66S_RD_BasoE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RD" & summary_HBG_high$Cell_type == "BasoE",]$Genotype,
                          R66S_RD_PolyE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RD" & summary_HBG_high$Cell_type == "PolyE",]$Genotype,
                          R66S_RD_OrthoE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RD" & summary_HBG_high$Cell_type == "OrthoE",]$Genotype,
                          R66S_RD_EIIE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RD" & summary_HBG_high$Cell_type == "EI-IE",]$Genotype)


ggVennDiagram(set_list_HBG_high,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_high)
sum(subset(summary_HBG_high, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RD"))$count)/sum(subset(summary_HBG_high, subset = treatment == "R66S-RD")$count)
# 0.4899406


######################################## Unique genotype count by stage between HBG low and high (SI_Out/SI_Out) #########

table_3rd_HBG_low <- table_3rd %>%
  filter(Normalized_HBG <= 2)

table_3rd_HBG_high <- table_3rd %>%
  filter(Normalized_HBG > 2)


summary_HBG_low <- table_3rd_HBG_low %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group == "SI_Out/SI_Out") %>%
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n())


summary_HBG_high <- table_3rd_HBG_high %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group == "SI_Out/SI_Out") %>%  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n())

## R-02 RNP
plot_data <- summary_HBG_low %>%
  filter(treatment == "R02-RNP") %>%
  group_by(Cell_type) %>%
  summarise(unique_genotypes = n_distinct(Genotype), .groups = "drop")

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = Cell_type, y = unique_genotypes)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Cell Type") +
  facet_wrap('Cell_type',
             nrow = 4,
             ncol = 2) + 
  ggtitle("R-02 RNP HBG Low: Unique SI_OUT/SI_OUT Count by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 12),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

plot_data <- summary_HBG_high %>%
  filter(treatment == "R02-RNP") %>%
  group_by(Cell_type) %>%
  summarise(unique_genotypes = n_distinct(Genotype), .groups = "drop")

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = Cell_type, y = unique_genotypes, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Cell Type") +
  ggtitle("R-02 RNP HBG High: Unique SI_OUT/SI_OUT Count by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 12),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))


# R-02 RD
## HBG Low
plot_data <- summary_HBG_low %>%
  filter(treatment == "R02-RD") %>%
  group_by(Cell_type) %>%
  summarise(unique_genotypes = n_distinct(Genotype), .groups = "drop")
plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))
ggplot(plot_data, aes(x = Cell_type, y = unique_genotypes, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Cell Type") +
  ggtitle("R-02 RD HBG Low: Unique Genotype Count by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 12),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

## HBG High
plot_data <- summary_HBG_high %>%
  filter(treatment == "R02-RD") %>%
  group_by(Cell_type) %>%
  summarise(unique_genotypes = n_distinct(Genotype), .groups = "drop")
plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))
ggplot(plot_data, aes(x = Cell_type, y = unique_genotypes, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Cell Type") +
  ggtitle("R-02 RD HBG High: Unique Genotype Count by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 12),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))


# R-66S RNP

## HBG Low
plot_data <- summary_HBG_low %>%
  filter(treatment == "R66S-RNP") %>%
  group_by(Cell_type) %>%
  summarise(unique_genotypes = n_distinct(Genotype), .groups = "drop")
plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))
ggplot(plot_data, aes(x = Cell_type, y = unique_genotypes, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Cell Type") +
  ggtitle("R-66S RNP HBG Low: Unique SI_Out/SI_Out Count by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 12),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

## HBG High
plot_data <- summary_HBG_high %>%
  filter(treatment == "R66S-RNP") %>%
  group_by(Cell_type) %>%
  summarise(unique_genotypes = n_distinct(Genotype), .groups = "drop")
plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))
ggplot(plot_data, aes(x = Cell_type, y = unique_genotypes, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Cell Type") +
  ggtitle("R-66S RNP HBG High: Unique SI_Out/SI_Out Count by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 12),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))


# R-66S RD

## HBG Low
plot_data <- summary_HBG_low %>%
  filter(treatment == "R66S-RD") %>%
  group_by(Cell_type) %>%
  summarise(unique_genotypes = n_distinct(Genotype), .groups = "drop")
plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))
ggplot(plot_data, aes(x = Cell_type, y = unique_genotypes, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Cell Type") +
  ggtitle("R-66S RD HBG Low: Unique SI_Out/SI_Out Count by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 12),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))

## HBG High
plot_data <- summary_HBG_high %>%
  filter(treatment == "R66S-RD") %>%
  group_by(Cell_type) %>%
  summarise(unique_genotypes = n_distinct(Genotype), .groups = "drop")
plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))
ggplot(plot_data, aes(x = Cell_type, y = unique_genotypes, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Cell Type") +
  ggtitle("R-66S RD HBG High: Unique SI_Out/SI_Out Count by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", color = "black", size = 12),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 14, face = "bold"),
        legend.text = element_text(size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5))


######################################## Unique genotype facet by stage between HBG low and high (SI_Out/SI_Out) #########
table_3rd_HBG_low <- table_3rd %>%
  filter(Normalized_HBG <= 2)
table_3rd_HBG_high <- table_3rd %>%
  filter(Normalized_HBG > 2)

df$Genotype_group <- gsub("_[0-9]+:[0-9]+", "", df$Genotype_group)

summary_HBG_low <- table_3rd_HBG_low %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group == "SI_Out/SI_Out") %>%
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(treatment, Cell_type, desc(count))  # Changed to desc(count) for high to low

summary_HBG_high <- table_3rd_HBG_high %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group == "SI_Out/SI_Out") %>%  
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(treatment, Cell_type, desc(count))  # Changed to desc(count) for high to low


unique_SIOUT_HBG_low <- summary_HBG_low %>%
  group_by(treatment,Cell_type) %>%
  summarise(counts = sum(count))

unique_SIOUT_HBG_high <- summary_HBG_high %>%
  group_by(treatment,Cell_type) %>%
  summarise(counts = sum(count))

## R-02 RNP - Top 10 genotypes per cell type
plot_data <- summary_HBG_low %>%
  filter(treatment == "R02-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RNP HBG Low: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R02-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RNP HBG High: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))

#R-02_RNP_top10_heteroSI_Out_by_cell_type_HBG_low_16x8

# R-02 RD
## HBG 
plot_data <- summary_HBG_low %>%
  filter(treatment == "R02-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RD HBG Low: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R02-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RD HBG High: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


# R-66S RNP

plot_data <- summary_HBG_low %>%
  filter(treatment == "R66S-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RNP HBG Low: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R66S-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RNP HBG High: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))

# R-66S RD

plot_data <- summary_HBG_low %>%
  filter(treatment == "R66S-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RD HBG Low: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R66S-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RD HBG High: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))

######################################## Unique genotype facet by stage between HBG low and high (SI_Out/SI_Out, ignore position info) #########
table_3rd_HBG_low <- table_3rd %>%
  filter(Normalized_HBG <= 2)
table_3rd_HBG_high <- table_3rd %>%
  filter(Normalized_HBG > 2)

table_3rd_HBG_low$Genotype <- gsub("_[0-9]+:[0-9]+", "", table_3rd_HBG_low$Genotype)
table_3rd_HBG_high$Genotype <- gsub("_[0-9]+:[0-9]+", "", table_3rd_HBG_high$Genotype)


summary_HBG_low <- table_3rd_HBG_low %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group == "SI_Out/SI_Out") %>%
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(treatment, Cell_type, desc(count))  # Changed to desc(count) for high to low

summary_HBG_high <- table_3rd_HBG_high %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group == "SI_Out/SI_Out") %>%  
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(treatment, Cell_type, desc(count))  # Changed to desc(count) for high to low


unique_SIOUT_HBG_low <- summary_HBG_low %>%
  group_by(treatment,Cell_type) %>%
  summarise(counts = sum(count))

unique_SIOUT_HBG_high <- summary_HBG_high %>%
  group_by(treatment,Cell_type) %>%
  summarise(counts = sum(count))

## R-02 RNP - Top 10 genotypes per cell type
plot_data <- summary_HBG_low %>%
  filter(treatment == "R02-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RNP HBG Low: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R02-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RNP HBG High: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))

#R-02_RNP_top10_heteroSI_Out_by_cell_type_HBG_low_16x8

# R-02 RD
## HBG 
plot_data <- summary_HBG_low %>%
  filter(treatment == "R02-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RD HBG Low: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R02-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RD HBG High: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


# R-66S RNP

plot_data <- summary_HBG_low %>%
  filter(treatment == "R66S-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RNP HBG Low: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R66S-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RNP HBG High: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))

# R-66S RD

plot_data <- summary_HBG_low %>%
  filter(treatment == "R66S-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RD HBG Low: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R66S-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RD HBG High: Top 10 SI_Out/SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


######################################## Unique genotype facet by stage between HBG low and high (homo_SI_Out, ignore position info) #########
table_3rd_HBG_low <- table_3rd %>%
  filter(Normalized_HBG <= 3.5)
table_3rd_HBG_high <- table_3rd %>%
  filter(Normalized_HBG > 3.5)

table_3rd_HBG_low$Genotype <- gsub("_[0-9]+:[0-9]+", "", table_3rd_HBG_low$Genotype)
table_3rd_HBG_high$Genotype <- gsub("_[0-9]+:[0-9]+", "", table_3rd_HBG_high$Genotype)


summary_HBG_low <- table_3rd_HBG_low %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group == "homo_SI_Out") %>%
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(treatment, Cell_type, desc(count))  # Changed to desc(count) for high to low

summary_HBG_high <- table_3rd_HBG_high %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group == "homo_SI_Out") %>%  
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(treatment, Cell_type, desc(count))  # Changed to desc(count) for high to low


unique_SIOUT_HBG_low <- summary_HBG_low %>%
  group_by(treatment,Cell_type) %>%
  summarise(counts = sum(count))

unique_SIOUT_HBG_high <- summary_HBG_high %>%
  group_by(treatment,Cell_type) %>%
  summarise(counts = sum(count))

## R-02 RNP - Top 10 genotypes per cell type
plot_data <- summary_HBG_low %>%
  filter(treatment == "R02-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE"))

plot_data <- plot_data %>%
  filter(!is.na(Cell_type),
         Cell_type != "NA")               # catch string "NA" too

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RNP HBG Low: Top 10 homo_SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R02-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE"))
plot_data <- plot_data %>%
  filter(!is.na(Cell_type),
         Cell_type != "NA")               # catch string "NA" too

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RNP HBG High: Top 10 homo_SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))




## Pairwised frequency
cell_type_levels <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                      "Early-OrthoE", "Mid-OrthoE")

# ── 1. Compute frequency normalized by total homo_SI_Out per Cell_type ────────

compute_freq <- function(summary_df, treat) {
  summary_df %>%
    filter(treatment == treat,
           !is.na(Cell_type), Cell_type != "NA",
           Cell_type %in% cell_type_levels) %>%
    group_by(Cell_type) %>%
    mutate(total = sum(count),
           freq  = count / total) %>%     # freq = this genotype / all homo_SI_Out
    ungroup()
}

freq_low  <- compute_freq(summary_HBG_low,  "R66S-RNP")
freq_high <- compute_freq(summary_HBG_high, "R66S-RNP")

# ── 2. Get top 10 genotypes per Cell_type based on HBG HIGH ──────────────────

top10_high <- freq_high %>%
  group_by(Cell_type) %>%
  slice_max(order_by = freq, n = 10, with_ties = FALSE) %>%
  ungroup() %>%
  select(Cell_type, Genotype)              # keep only Cell_type + Genotype as reference

# ── 3. Filter HBG low to same top 10 genotypes as HBG high ───────────────────

freq_low_filtered <- freq_low %>%
  inner_join(top10_high, by = c("Cell_type", "Genotype"))

# ── 4. Combine for pairwise comparison ───────────────────────────────────────

plot_combined <- bind_rows(
  freq_high %>%
    inner_join(top10_high, by = c("Cell_type", "Genotype")) %>%
    mutate(HBG_status = "HBG high"),
  freq_low_filtered %>%
    mutate(HBG_status = "HBG low")
) %>%
  mutate(Cell_type = factor(Cell_type, levels = cell_type_levels))

# ── 5. Compute pairwise stats per Cell_type ───────────────────────────────────

stat_test <- plot_combined %>%
  group_by(Cell_type) %>%
  filter(n_distinct(HBG_status) == 2, n() >= 4) %>%
  group_modify(~ {
    tryCatch(
      wilcox_test(.x, freq ~ HBG_status),
      error = function(e) {
        message("Skipping: ", unique(.x$Cell_type), " - ", conditionMessage(e))
        NULL
      }
    )
  }) %>%
  ungroup() %>%
  filter(!is.null(.)) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance(cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                   symbols   = c("***", "**", "*", "ns"))

stat_test <- tryCatch(
  stat_test %>% add_xy_position(x = "HBG_status"),
  error = function(e) {
    message("add_xy_position failed, using manual positions")
    stat_test %>% mutate(y.position = 0.8, xmin = 1, xmax = 2)
  }
)

cat("Significant comparisons:", nrow(stat_test), "\n")

# ── 6. Plot: HBG high and low side by side, faceted by Cell_type ──────────────
# ── 6. Plot ───────────────────────────────────────────────────────────────────

# prepare significance labels for geom_text
if (nrow(stat_test) > 0) {
  sig_labels <- stat_test %>%
    select(Cell_type, p.adj.signif) %>%
    filter(p.adj.signif != "ns")
} else {
  sig_labels <- NULL
}

p <- ggplot(plot_combined,
            aes(x    = reorder_within(Genotype, -freq, Cell_type),
                y    = freq,
                fill = HBG_status)) +
  geom_bar(stat     = "identity",
           color    = "black",
           width    = 0.8,
           position = "dodge") +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0.02),
                     labels = scales::percent_format()) +
  scale_fill_manual(values = c("HBG low"  = "#0AAFF5",
                               "HBG high" = "#F8766D"),
                    name   = "HBG Status") +
  facet_wrap(~ Cell_type,
             nrow   = 3, ncol = 2,
             scales = "free_x") +
  ggtitle("R-02 RNP: Top 10 homo_SI_Out Genotype Frequencies (HBG High vs Low)") +
  ylab("Frequency (within homo_SI_Out)") +
  xlab("Genotype") +
  theme_bw() +
  theme(
    axis.text.x      = element_text(angle = 45, vjust = 1, hjust = 1,
                                    face = "bold", color = "black", size = 6),
    axis.text.y      = element_text(face = "bold", color = "black", size = 8),
    axis.title.x     = element_text(size = 12, face = "bold"),
    axis.title.y     = element_text(size = 12, face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position  = "right",
    legend.title     = element_text(face = "bold"),
    strip.text       = element_text(size = 10, face = "bold"),
    plot.title       = element_text(size = 14, face = "bold", hjust = 0.5)
  )

# ── Add significance as text in top-right of each facet ───────────────────────
if (!is.null(sig_labels) && nrow(sig_labels) > 0) {
  p <- p +
    geom_text(data        = sig_labels,
              aes(x       = Inf,
                  y       = Inf,
                  label   = p.adj.signif),
              inherit.aes = FALSE,
              hjust        = 1.2,
              vjust        = 1.5,
              size         = 5,
              fontface     = "bold",
              color        = "black")
}

print(p)
#R-02_RNP_top10_heteroSI_Out_by_cell_type_HBG_low_16x8

# R-02 RD
## HBG 
plot_data <- summary_HBG_low %>%
  filter(treatment == "R02-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RD HBG Low: Top 10 homo_SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R02-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-02 RD HBG High: Top 10 homo_SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


# R-66S RNP

plot_data <- summary_HBG_low %>%
  filter(treatment == "R66S-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE"))

plot_data <- plot_data %>%
  filter(!is.na(Cell_type),
         Cell_type != "NA")               # catch string "NA" too

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RNP HBG Low: Top 10 homo_SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 0, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R66S-RNP") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE"))

plot_data <- plot_data %>%
  filter(!is.na(Cell_type),
         Cell_type != "NA")               # catch string "NA" too

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RNP HBG High: Top 10 homo_SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))

# R-66S RD

plot_data <- summary_HBG_low %>%
  filter(treatment == "R66S-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RD HBG Low: Top 10 homo_SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))


plot_data <- summary_HBG_high %>%
  filter(treatment == "R66S-RD") %>%
  group_by(Cell_type) %>%
  slice_max(order_by = count, n = 10, with_ties = FALSE) %>%
  arrange(desc(count)) %>%
  mutate(rank = row_number()) %>%
  ungroup()

plot_data$Cell_type <- factor(plot_data$Cell_type, 
                              levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE",
                                         "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "EI-IE"))

ggplot(plot_data, aes(x = reorder_within(Genotype, -count, Cell_type), y = count, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_x_reordered() +
  scale_y_continuous(expand = c(0, 0)) +
  cowplot::theme_minimal_hgrid() +
  ylab("Count") +
  xlab("Genotype") +
  facet_wrap(~Cell_type,
             nrow = 4,
             ncol = 2,
             scales = "free_x") + 
  ggtitle("R-66S RD HBG High: Top 10 homo_SI_Out Genotypes by Cell Type") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5, face = "bold", color = "black", size = 6),
        axis.text.y = element_text(face = "bold", color = "black", size = 8),
        axis.title.x = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5))





################## Unique genotype by stage between HBG low and high (no EI-IE) ##############

merged_cell_type = c("ProE", "BasoE", "PolyE", "OrthoE")

table_3rd_HBG_low <- table_3rd %>%
  filter(Normalized_HBG <= 2)

table_3rd_HBG_high <- table_3rd %>%
  filter(Normalized_HBG > 2)

table_3rd_HBG_low$Cell_type[table_3rd_HBG_low$Cell_type == "Early-PolyE"] <- "PolyE"
table_3rd_HBG_low$Cell_type[table_3rd_HBG_low$Cell_type == "Late-PolyE"] <- "PolyE"
table_3rd_HBG_low$Cell_type[table_3rd_HBG_low$Cell_type == "Early-OrthoE"] <- "OrthoE"
table_3rd_HBG_low$Cell_type[table_3rd_HBG_low$Cell_type == "Mid-OrthoE"] <- "OrthoE"
table_3rd_HBG_low$Cell_type[table_3rd_HBG_low$Cell_type == "Late-OrthoE"] <- "OrthoE"

table_3rd_HBG_high$Cell_type[table_3rd_HBG_high$Cell_type == "Early-PolyE"] <- "PolyE"
table_3rd_HBG_high$Cell_type[table_3rd_HBG_high$Cell_type == "Late-PolyE"] <- "PolyE"
table_3rd_HBG_high$Cell_type[table_3rd_HBG_high$Cell_type == "Early-OrthoE"] <- "OrthoE"
table_3rd_HBG_high$Cell_type[table_3rd_HBG_high$Cell_type == "Mid-OrthoE"] <- "OrthoE"
table_3rd_HBG_high$Cell_type[table_3rd_HBG_high$Cell_type == "Late-OrthoE"] <- "OrthoE"


summary_HBG_low <- table_3rd_HBG_low %>%
  filter(Cell_type %in% merged_cell_type) %>%
  filter(Genotype != "Too_few_reads" & Genotype != "NULL/NULL" & Genotype != "multi" & Genotype != "HBB-null") %>%
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n())


summary_HBG_high <- table_3rd_HBG_high %>%
  filter(Cell_type %in% merged_cell_type) %>%
  filter(Genotype != "Too_few_reads" & Genotype != "NULL/NULL" & Genotype != "multi" & Genotype != "HBB-null") %>%
  group_by(treatment, Cell_type, Genotype) %>%
  summarise(count = n())

## R-02 RNP

set_list_HBG_low <- list(R02_RNP_ProE = summary_HBG_low[summary_HBG_low$treatment == "R02-RNP" & summary_HBG_low$Cell_type == "ProE",]$Genotype, 
                         R02_RNP_BasoE = summary_HBG_low[summary_HBG_low$treatment == "R02-RNP" & summary_HBG_low$Cell_type == "BasoE",]$Genotype,
                         R02_RNP_PolyE = summary_HBG_low[summary_HBG_low$treatment == "R02-RNP" & summary_HBG_low$Cell_type == "PolyE",]$Genotype,
                         R02_RNP_OrthoE = summary_HBG_low[summary_HBG_low$treatment == "R02-RNP" & summary_HBG_low$Cell_type == "OrthoE",]$Genotype)


ggVennDiagram(set_list_HBG_low,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_low)
sum(subset(summary_HBG_low, subset = (Genotype %in% overlap_all) & (treatment == "R02-RNP"))$count)/sum(subset(summary_HBG_low, subset = treatment == "R02-RNP")$count)
# 0.7437397

set_list_HBG_high <- list(R02_RNP_ProE = summary_HBG_high[summary_HBG_high$treatment == "R02-RNP" & summary_HBG_high$Cell_type == "ProE",]$Genotype, 
                          R02_RNP_BasoE = summary_HBG_high[summary_HBG_high$treatment == "R02-RNP" & summary_HBG_high$Cell_type == "BasoE",]$Genotype,
                          R02_RNP_PolyE = summary_HBG_high[summary_HBG_high$treatment == "R02-RNP" & summary_HBG_high$Cell_type == "PolyE",]$Genotype,
                          R02_RNP_OrthoE = summary_HBG_high[summary_HBG_high$treatment == "R02-RNP" & summary_HBG_high$Cell_type == "OrthoE",]$Genotype)


ggVennDiagram(set_list_HBG_high,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_high)
sum(subset(summary_HBG_high, subset = (Genotype %in% overlap_all) & (treatment == "R02-RNP"))$count)/sum(subset(summary_HBG_high, subset = treatment == "R02-RNP")$count)
# 0.7331242



## R-02 RD

set_list_HBG_low <- list(R02_RD_ProE = summary_HBG_low[summary_HBG_low$treatment == "R02-RD" & summary_HBG_low$Cell_type == "ProE",]$Genotype, 
                         R02_RD_BasoE = summary_HBG_low[summary_HBG_low$treatment == "R02-RD" & summary_HBG_low$Cell_type == "BasoE",]$Genotype,
                         R02_RD_PolyE = summary_HBG_low[summary_HBG_low$treatment == "R02-RD" & summary_HBG_low$Cell_type == "PolyE",]$Genotype,
                         R02_RD_OrthoE = summary_HBG_low[summary_HBG_low$treatment == "R02-RD" & summary_HBG_low$Cell_type == "OrthoE",]$Genotype)


ggVennDiagram(set_list_HBG_low,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_low)
sum(subset(summary_HBG_low, subset = (Genotype %in% overlap_all) & (treatment == "R02-RD"))$count)/sum(subset(summary_HBG_low, subset = treatment == "R02-RD")$count)
#0.8069325

set_list_HBG_high <- list(R02_RD_ProE = summary_HBG_high[summary_HBG_high$treatment == "R02-RD" & summary_HBG_high$Cell_type == "ProE",]$Genotype, 
                          R02_RD_BasoE = summary_HBG_high[summary_HBG_high$treatment == "R02-RD" & summary_HBG_high$Cell_type == "BasoE",]$Genotype,
                          R02_RD_PolyE = summary_HBG_high[summary_HBG_high$treatment == "R02-RD" & summary_HBG_high$Cell_type == "PolyE",]$Genotype,
                          R02_RD_OrthoE = summary_HBG_high[summary_HBG_high$treatment == "R02-RD" & summary_HBG_high$Cell_type == "OrthoE",]$Genotype)


ggVennDiagram(set_list_HBG_high,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_high)
sum(subset(summary_HBG_high, subset = (Genotype %in% overlap_all) & (treatment == "R02-RD"))$count)/sum(subset(summary_HBG_high, subset = treatment == "R02-RD")$count)
# 0.7439245



## R-66S RNP

set_list_HBG_low <- list(R66S_RNP_ProE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RNP" & summary_HBG_low$Cell_type == "ProE",]$Genotype, 
                         R66S_RNP_BasoE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RNP" & summary_HBG_low$Cell_type == "BasoE",]$Genotype,
                         R66S_RNP_PolyE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RNP" & summary_HBG_low$Cell_type == "PolyE",]$Genotype,
                         R66S_RNP_OrthoE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RNP" & summary_HBG_low$Cell_type == "OrthoE",]$Genotype)


ggVennDiagram(set_list_HBG_low,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_low)
sum(subset(summary_HBG_low, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RNP"))$count)/sum(subset(summary_HBG_low, subset = treatment == "R66S-RNP")$count)
# 0.5132431

set_list_HBG_high <- list(R66S_RNP_ProE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RNP" & summary_HBG_high$Cell_type == "ProE",]$Genotype, 
                          R66S_RNP_BasoE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RNP" & summary_HBG_high$Cell_type == "BasoE",]$Genotype,
                          R66S_RNP_PolyE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RNP" & summary_HBG_high$Cell_type == "PolyE",]$Genotype,
                          R66S_RNP_OrthoE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RNP" & summary_HBG_high$Cell_type == "OrthoE",]$Genotype)


ggVennDiagram(set_list_HBG_high,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_high)
sum(subset(summary_HBG_high, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RNP"))$count)/sum(subset(summary_HBG_high, subset = treatment == "R66S-RNP")$count)
# 0.5380418



## R-66S RD

set_list_HBG_low <- list(R66S_RD_ProE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RD" & summary_HBG_low$Cell_type == "ProE",]$Genotype, 
                         R66S_RD_BasoE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RD" & summary_HBG_low$Cell_type == "BasoE",]$Genotype,
                         R66S_RD_PolyE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RD" & summary_HBG_low$Cell_type == "PolyE",]$Genotype,
                         R66S_RD_OrthoE = summary_HBG_low[summary_HBG_low$treatment == "R66S-RD" & summary_HBG_low$Cell_type == "OrthoE",]$Genotype)


ggVennDiagram(set_list_HBG_low,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_low)
sum(subset(summary_HBG_low, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RD"))$count)/sum(subset(summary_HBG_low, subset = treatment == "R66S-RD")$count)
# 0.7657909

set_list_HBG_high <- list(R66S_RD_ProE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RD" & summary_HBG_high$Cell_type == "ProE",]$Genotype, 
                          R66S_RD_BasoE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RD" & summary_HBG_high$Cell_type == "BasoE",]$Genotype,
                          R66S_RD_PolyE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RD" & summary_HBG_high$Cell_type == "PolyE",]$Genotype,
                          R66S_RD_OrthoE = summary_HBG_high[summary_HBG_high$treatment == "R66S-RD" & summary_HBG_high$Cell_type == "OrthoE",]$Genotype)


ggVennDiagram(set_list_HBG_high,label_alpha = 0, category.names = merged_cell_type)  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list_HBG_high)
sum(subset(summary_HBG_high, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RD"))$count)/sum(subset(summary_HBG_high, subset = treatment == "R66S-RD")$count)
#0.6689396


################## Unique genotype between EI-IE and HBG -low or -high cluster ##############
merged_cell_type = c("EI-IE","Late-OrthoE")

table_3rd_labled <- table_3rd %>%
  mutate(HBG_cluster = case_when(Normalized_HBG <= 2 ~ "HBG_low",
                                 Normalized_HBG > 2 ~ "HBG_high"))

summary <- table_3rd_labled %>%
  filter(Cell_type %in% merged_cell_type) %>%
  filter(Genotype != "Too_few_reads" & Genotype != "NULL/NULL" & Genotype != "multi" & Genotype != "HBB-null") %>%
  group_by(treatment, Cell_type, Genotype, HBG_cluster) %>%
  summarise(count = n())

## R-02 RNP
set_list <- list(R02_RNP_EIIE = summary[summary$treatment == "R02-RNP" & summary$Cell_type == "EI-IE",]$Genotype, 
                         R02_RNP_HBG_low = summary[summary$treatment == "R02-RNP" & summary$Cell_type == "Late-OrthoE" & summary$HBG_cluster == "HBG_low",]$Genotype,
                         R02_RNP_HBG_high = summary[summary$treatment == "R02-RNP" & summary$Cell_type == "Late-OrthoE" & summary$HBG_cluster == "HBG_high",]$Genotype)

ggVennDiagram(set_list,label_alpha = 0, category.names = "")  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list)
sum(subset(summary, subset = (Genotype %in% overlap_all) & (treatment == "R02-RNP"))$count)/sum(subset(summary, subset = treatment == "R02-RNP")$count)
#0.3825799

## R-02 RD
set_list <- list(R02_RD_EIIE = summary[summary$treatment == "R02-RD" & summary$Cell_type == "EI-IE",]$Genotype, 
                 R02_RD_HBG_low = summary[summary$treatment == "R02-RD" & summary$Cell_type == "Late-OrthoE" & summary$HBG_cluster == "HBG_low",]$Genotype,
                 R02_RD_HBG_high = summary[summary$treatment == "R02-RD" & summary$Cell_type == "Late-OrthoE" & summary$HBG_cluster == "HBG_high",]$Genotype)

ggVennDiagram(set_list,label_alpha = 0, category.names = "")  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list)
sum(subset(summary, subset = (Genotype %in% overlap_all) & (treatment == "R02-RD"))$count)/sum(subset(summary, subset = treatment == "R02-RD")$count)
#0.5094817


## R-66S RNP
set_list <- list(R66S_RNP_EIIE = summary[summary$treatment == "R66S-RNP" & summary$Cell_type == "EI-IE",]$Genotype, 
                 R66S_RNP_HBG_low = summary[summary$treatment == "R66S-RNP" & summary$Cell_type == "Late-OrthoE" & summary$HBG_cluster == "HBG_low",]$Genotype,
                 R66S_RNP_HBG_high = summary[summary$treatment == "R66S-RNP" & summary$Cell_type == "Late-OrthoE" & summary$HBG_cluster == "HBG_high",]$Genotype)

ggVennDiagram(set_list,label_alpha = 0, category.names = "")  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list)
sum(subset(summary, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RNP"))$count)/sum(subset(summary, subset = treatment == "R66S-RNP")$count)
#0.1642371

## R-66S RD
set_list <- list(R66S_RD_EIIE = summary[summary$treatment == "R66S-RD" & summary$Cell_type == "EI-IE",]$Genotype, 
                 R66S_RD_HBG_low = summary[summary$treatment == "R66S-RD" & summary$Cell_type == "Late-OrthoE" & summary$HBG_cluster == "HBG_low",]$Genotype,
                 R66S_RD_HBG_high = summary[summary$treatment == "R66S-RD" & summary$Cell_type == "Late-OrthoE" & summary$HBG_cluster == "HBG_high",]$Genotype)

ggVennDiagram(set_list,label_alpha = 0, category.names = "")  +
  ggplot2::scale_fill_gradient(low="lightblue",high = "yellow")

overlap_all <- Reduce(intersect, set_list)
sum(subset(summary, subset = (Genotype %in% overlap_all) & (treatment == "R66S-RD"))$count)/sum(subset(summary, subset = treatment == "R66S-RD")$count)
#0.3912111

################### Genotype group ##################
table_all_genotype %>%
  filter(treatment == 'R02-RNP') %>%
  group_by(Day, Genotype_group) %>%
  count() %>%
  filter(Genotype_group %in% c("SI_In/LI", "LI/LI","SI_Out/LI", "SCD/LI"))

table_all_genotype %>%
  group_by(treatment) %>%
  count()

table_3rd %>%
     filter(treatment == "UT") %>%
     group_by(Cell_type) %>%
     summarise(mean_n = mean( Normalized_HBB, na.rm = TRUE)) %>%
     arrange(mean_n)






########### HBB Transcript vs Genotyping Library ###############
genotyping_library <- read.csv(file = "/Users/mingmingcao/Desktop/Desktop_Ming/scRNAseq/scHBB/scHBB/3rd/Genotyping/Results/genotyping_matrix.csv", header = TRUE)

transcriptvsgenotype <- left_join(table_3rd, genotyping_library, by = "X")

transcriptvsgenotype_filtered <- transcriptvsgenotype %>%
  filter(HBB > 100) %>%
  filter(Total_valid_count > 100)

ggplot(data = transcriptvsgenotype_filtered, aes(x = HBB, y = Total_valid_count)) +
  geom_smooth(method = lm, color = "black", size = 0.5) + 
  theme_bw() +
  geom_point(size = 0.5)

ggplot(data = transcriptvsgenotype_filtered, aes(x = HBB/nCount_RNA.x, y = Total_valid_count)) +
  geom_smooth(method = lm, color = "black", size = 0.5) + 
  theme_bw() +
  geom_point(size = 0.5)

ggplot(data = transcriptvsgenotype_filtered, aes(x = Normalized_HBB, y = Total_valid_count)) +
  geom_smooth(method = lm,color = "black", size = 0.5) + 
  theme_bw() +
  geom_point(size = 0.5)

ggplot(data = transcriptvsgenotype_filtered, aes(x = HBB, y = Total_valid_count, color = Genotype_group.x)) +
  geom_point(size = 0.5) +
  geom_smooth(method = lm,color = "black", size = 0.5) + 
  facet_wrap('Genotype_group.x',
             nrow = 6,
             ncol = 6)

ggplot(data = transcriptvsgenotype_filtered, aes(x = HBB/nCount_RNA.x, y = Total_valid_count, color = treatment)) +
  geom_point(size = 0.5) +
  geom_smooth(method = lm,color = "black", size = 0.5) + 
  facet_wrap('treatment',
             nrow = 1,
             ncol = 5)

ggplot(data = transcriptvsgenotype_filtered, aes(x = HBB, y = Total_valid_count, color = seurat_clusters)) +
  geom_point(size = 0.5) +
  geom_smooth(method = lm,color = "black", size = 0.5) + 
  facet_wrap('seurat_clusters',
             nrow = 4,
             ncol = 5)


ggplot(data = transcriptvsgenotype_filtered, aes(x = HBB, y = Total_valid_count, color = orig.ident)) +
  geom_point(size = 0.5) +
  geom_smooth(method = lm,color = "black", size = 0.5) + 
  facet_wrap('orig.ident',
             nrow = 4,
             ncol = 5)


plot_ly(transcriptvsgenotype_filtered, x = ~HBB, y = ~Total_valid_count, z = ~HBG, 
        type = 'scatter3d', mode = 'markers', size = 0.5)



################## Main Figure 6: ####################
# Preparation 
## Common sets
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

## Reassign table_3rd into a new matrix 
table_MF6 <- table_3rd %>%
  filter(Cell_type %in% cell_type)
## Relabel homo_SCD from UT to be homo_SCD (UT)
table_MF6$Genotype_group[table_MF6$Genotype_group == "homo_SCD" & table_MF6$treatment == "UT"] <- "homo_SCD_UT"
table_MF6$Genotype_group[table_MF6$Genotype_group == "homo_SCD_UT" & table_MF6$treatment != "UT"] <- "homo_SCD"


## Define and label HBG-high and HBG-low cells
table_all_genotype_by_celltype_HBG_low <- table_MF6 %>%
  filter(Normalized_HBG <= 3.5)

table_all_genotype_by_celltype_HBG_high <- table_MF6 %>%
  filter(Normalized_HBG > 3.5)

table_all_genotype_by_celltype_HBG_low$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_low$Cell_type,
  levels = cell_type
)

table_all_genotype_by_celltype_HBG_high$Cell_type <- factor(
  table_all_genotype_by_celltype_HBG_high$Cell_type,
  levels = cell_type
)

## High to Low ratio 
table_HBG_ratio_by_celltype <- table_MF6 %>%
  mutate("HBG_status" = ifelse(Normalized_HBG_noHBB > 3.5, "HBG_high", "HBG_low")) %>%
  group_by(Cell_type, HBG_status) %>%
  summarise("n" = n(), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = HBG_status, values_from = n, values_fill = 0) %>%
  mutate("Total" = HBG_high + HBG_low) %>%
  mutate("Pct_HBG_high" = HBG_high / Total * 100) %>%
  mutate("H2L_Ratio" = HBG_high / HBG_low) %>%
  mutate("Normalized_H2L_Ratio" = log2(HBG_high / HBG_low))
table_HBG_ratio_by_celltype$Cell_type <- factor(
  table_HBG_ratio_by_celltype$Cell_type,
  levels = cell_type
)
table_HBG_ratio_by_celltype <- table_HBG_ratio_by_celltype %>%
  arrange(Cell_type)
## 


table_all_genotype_by_celltype_HBG_low_labeled <- table_all_genotype_by_celltype_HBG_low %>%
  mutate(HBG_status = "HBG low")

table_all_genotype_by_celltype_HBG_high_labeled <- table_all_genotype_by_celltype_HBG_high %>%
  mutate(HBG_status = "HBG high")

table_combined <- bind_rows(
  table_all_genotype_by_celltype_HBG_low_labeled,
  table_all_genotype_by_celltype_HBG_high_labeled
)

table_combined$Cell_type <- factor(table_combined$Cell_type, levels = cell_type)
table_combined$HBG_status <- factor(table_combined$HBG_status, levels = c("HBG low", "HBG high"))

## Define the genotype groups by if containing disruptive genotype
genotype_ppindel <- c("SI_In/SI_In", "homo_SI_In")
genotype_pp <- c("homo_SCD", "homo_HDR", "homo_HBD", "HDR/SCD", "HDR/HBD", "HBD/SCD")
genotype_pm <- c("HDR/SI_Out", "HBD/SI_Out", "SCD/SI_Out", "SI_In/SI_Out", "HDR/LD", "HBD/LD", "SCD/LD", "SI_In/LD")
genotype_mm <- c("SI_Out/SI_Out", "homo_SI_Out", "SI_Out/LD", "LD/LD", "homo_LD") 
genotype_wt <- "homo_SCD_UT"

genotype_all <- c(genotype_wt, genotype_pp, genotype_ppindel, genotype_pm, genotype_mm) 
#### A. Violin plot of HBG for treated samples #############

cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","EI-IE")

genotype_all <- c(
  "homo_SCD_UT",
  "homo_HDR",
  #"HDR/SCD",
  #"HDR/SI_Out",
  #"homo_SCD",
  #"SCD/SI_Out",
  #"homo_HBD",
  #"SI_In/LD",
  "SI_In/SI_In",
  #"homo_SI_In",
  "SI_In/SI_Out",
  #"SI_Out/LD",
  #"homo_SI_Out",
  #"homo_LD",
  "SI_Out/SI_Out"
)

#genotype_all <- c(genotype_wt, genotype_pp, genotype_ppindel, genotype_pm, genotype_mm) 

filtered_table <- table_3rd %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group %in% genotype_all) %>%
  group_by(Cell_type, Genotype_group)

filtered_table$Genotype_group[filtered_table$Genotype_group == "homo_SCD" & filtered_table$treatment == "UT"] <- "homo_SCD_UT"
filtered_table$Genotype_group[filtered_table$Genotype_group == "homo_SCD_UT" & filtered_table$treatment != "UT"] <- "homo_SCD"


# update: 20260805 - no HBB version
ggplot(filtered_table %>%
         filter(!is.na(Normalized_HBG_noHBB),
                !is.na(Cell_type),
                !is.na(Genotype_group),
                Genotype_group != "NA",          # ← catch string "NA" too
                Genotype_group %in% genotype_all),
       aes(x = factor(Cell_type, levels = cell_type),
           y = Normalized_HBG_noHBB,
           fill = Cell_type)) +
  geom_violin(scale = "width", trim = FALSE) +
  #geom_point() +
  #geom_boxplot(width = 0.1, fill = "white",
  #             outlier.size = 0.3, outlier.alpha = 0.3) +
  facet_wrap(~ factor(Genotype_group, levels = genotype_all),
             nrow = 1) +
  #scale_fill_manual(values = base_colors) +
  scale_y_continuous(limits = c(-2.5, 10),
                     breaks = seq(-2.5, 10, by = 1)) +
  ylim(-2.5,10) +
  scale_fill_manual(values = c("ProE" = "#F45E5A","BasoE"="#C18504","Early-PolyE"= "#6BA205", "Late-PolyE" = "#17B555", 
                               "Early-OrthoE" = "#18B3B7", "Mid-OrthoE" = "#1395FF", "Late-OrthoE" = "#B85EFF", "EI-IE" = "#FC41C1")) + 
  
  theme_classic() +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y      = element_text(face = "bold", size = 11),
    strip.text       = element_text(face = "bold", size = 11),
    strip.background = element_rect(fill = "white", color = "black"),
    panel.border     = element_rect(color = "black", fill = NA),
    legend.position  = "none"
  ) +
  labs(x     = NULL,
       y     = "Normalized HBG (HBB excluded)",
       title = "Normalized HBG Expression by Cell Type and Genotype")


## sacle by count instead of normalize to ratio
ggplot(filtered_table %>%
         filter(!is.na(Normalized_HBG),
                !is.na(Cell_type),
                !is.na(Genotype_group),
                Genotype_group != "NA",
                Genotype_group %in% genotype_all),
       aes(x = factor(Cell_type, levels = cell_type),
           y = Normalized_HBG,
           fill = Cell_type)) +
  geom_violin(scale = "count",        # ← width proportional to cell count
              trim  = FALSE) +
  geom_boxplot(width         = 0.05,  # ← thin boxplot inside to show median
               fill          = "white",
               outlier.shape = NA) +  # hide outliers since violin shows distribution
  facet_wrap(~ factor(Genotype_group, levels = genotype_all), nrow = 1) +
  scale_fill_manual(values = c(
    "ProE"         = "#F45E5A",
    "BasoE"        = "#C18504",
    "Early-PolyE"  = "#6BA205",
    "Late-PolyE"   = "#17B555",
    "Early-OrthoE" = "#18B3B7",
    "Mid-OrthoE"   = "#1395FF",
    "Late-OrthoE"  = "#B85EFF",
    "EI-IE"        = "#FC41C1")) +
  ylim(-2.5, 10) +
  theme_classic() +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y      = element_text(face = "bold", size = 11),
    strip.text       = element_text(face = "bold", size = 11),
    strip.background = element_rect(fill = "white", color = "black"),
    panel.border     = element_rect(color = "black", fill = NA),
    legend.position  = "none"
  ) +
  labs(x     = NULL,
       y     = "Normalized HBG",
       title = "Normalized HBG Expression by Cell Type and Genotype")

## alternative: show the number on top
# Add count labels on top of each violin
count_data <- filtered_table %>%
  filter(!is.na(Normalized_HBG), !is.na(Cell_type),
         !is.na(Genotype_group), Genotype_group %in% genotype_all) %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(n = n(), y_pos = 9.5, .groups = "drop")   # y_pos just below ylim top



ggplot(filtered_table %>%
         filter(!is.na(Normalized_HBG),
                !is.na(Cell_type),
                !is.na(Genotype_group),
                Genotype_group != "NA",          # ← catch string "NA" too
                Genotype_group %in% genotype_all),
       aes(x = factor(Cell_type, levels = cell_type),
           y = Normalized_HBG,
           fill = Cell_type)) +
  geom_violin(scale = "width", trim = FALSE) +
  #geom_point() +
  #geom_boxplot(width = 0.1, fill = "white",
  #             outlier.size = 0.3, outlier.alpha = 0.3) +
  facet_wrap(~ factor(Genotype_group, levels = genotype_all),
             nrow = 1) +
  #scale_fill_manual(values = base_colors) +
  #scale_y_continuous(limits = c(-2, 10),
  #                   breaks = seq(-2, 10, by = 1)) +
  scale_fill_manual(values = c("ProE" = "#F45E5A","BasoE"="#C18504","Early-PolyE"= "#6BA205", "Late-PolyE" = "#17B555", 
                               "Early-OrthoE" = "#18B3B7", "Mid-OrthoE" = "#1395FF", "Late-OrthoE" = "#B85EFF", "EI-IE" = "#FC41C1")) + 
  ylim(-2.5,10) +
  theme_classic() +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y      = element_text(face = "bold", size = 11),
    strip.text       = element_text(face = "bold", size = 11),
    strip.background = element_rect(fill = "white", color = "black"),
    panel.border     = element_rect(color = "black", fill = NA),
    legend.position  = "none"
  ) +
  labs(x     = NULL,
       y     = "Normalized HBG",
       title = "Normalized HBG Expression by Cell Type and Genotype") +
  geom_text(data  = count_data,
            aes(x = factor(Cell_type, levels = cell_type),
                y = y_pos, label = n),
            size  = 2.5, color = "black", inherit.aes = FALSE)

#### B. Stage-resolve genotype analysis (HBG-high) ####
selected_genotypes <- c("homo_SCD_UT", "homo_HDR", "SI_In/SI_In", "SI_In/SI_Out", "SI_Out/SI_Out")
selected_genotypes <- genotype_all
# ── 1. Compute ratio per treatment (replicates) ───────────────────────────────

plot_data_treat <- table_combined %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group %in% selected_genotypes) %>%
  group_by(treatment, Cell_type, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(treatment, Cell_type) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data_treat$Genotype_group[plot_data_treat$Genotype_group == "homo_HDR" & plot_data_treat$treatment == "R66S-RNP"] <- ""
plot_data_treat$Genotype_group[plot_data_treat$Genotype_group == "homo_HDR" & plot_data_treat$treatment == "R02-RNP"] <- ""


# ── 2. Compute mean ± SD across treatments ────────────────────────────────────

plot_data_summary <- plot_data_treat %>%
  filter(HBG_status == "HBG high") %>%
  group_by(Cell_type, Genotype_group) %>%
  summarise(
    mean_ratio = mean(ratio, na.rm = TRUE),
    sd_ratio   = sd(ratio,   na.rm = TRUE),
    se_ratio   = sd_ratio / sqrt(n()),        # standard error alternative
    .groups    = "drop"
  ) %>%
  mutate(Cell_type     = factor(Cell_type,     levels = cell_type),
         Genotype_group = factor(Genotype_group, levels = selected_genotypes))

# ── 3. Plot ───────────────────────────────────────────────────────────────────

ggplot((plot_data_summary %>% filter(Genotype_group %in%selected_genotypes)),
       aes(x = Cell_type, y = mean_ratio, fill = Cell_type)) +
  geom_bar(stat = "identity", color = "black", size = 0.3) +
  geom_errorbar(aes(ymin = mean_ratio - sd_ratio,
                    ymax = mean_ratio + sd_ratio),
                width = 0.3, linewidth = 0.6) +          # sd error bar
  scale_y_continuous(expand = c(0, 0),
                     labels = scales::percent_format(),
                     limits = c(0, 1)) +
  facet_wrap(~Genotype_group, nrow = 4) +
  ggtitle("HBG-high Cells Frequency Across Erythroid") +
  ylab("HBG-high Cell% (mean ± SD across treatments)") +
  xlab(NULL) +
  theme_classic() +
  theme(
    axis.text.x      = element_text(angle = 45, vjust = 1, hjust = 1,
                                    face = "bold", color = "black", size = 12),
    axis.text.y      = element_text(face = "bold", color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(color = "black", fill = NA, size = 0.8),
    strip.background = element_rect(fill = "white", color = "black", size = 0.8),
    strip.text       = element_text(face = "bold", size = 11),
    legend.position  = "none"
  )


# Supp Figure
plot_data <- table_combined %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group %in% genotype_all) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, Genotype_group) %>%
  mutate(total = sum(count),
         ratio = count / total)

plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type)

ggplot((plot_data %>% filter(HBG_status == "HBG high")),
       aes(x = factor(Cell_type, levels = cell_type), 
           y = ratio, 
           fill = Cell_type)) +
  geom_bar(position = "stack", 
           stat = "identity", color = "black", size = 0.3) +
  scale_alpha_manual(values = c("HBG low" = 0.5, "HBG high" = 1.0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::percent_format()) +
  cowplot::theme_minimal_hgrid() +
  ylab("HBG-high Cell%") +
  xlab("Cell Type") +
  facet_wrap(~factor(Genotype_group, levels = genotype_all)) +
  ggtitle("HBG-high Cells Frequency Across Erythroid") +
  theme_classic() +                                       # gives the box frame
  theme(
    axis.text.x   = element_text(angle = 45, vjust = 1, hjust = 1,
                                 face = "bold", color = "black", size = 12),
    axis.text.y   = element_text(face = "bold", color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border  = element_rect(color = "black", fill = NA, size = 0.8),  # box frame
    strip.background = element_rect(fill = "white", color = "black", size = 0.8),
    strip.text    = element_text(face = "bold", size = 11)
  )

#### C. Heatmap of state-resolved differences in genotype frequency between HBG-high and HBG-low cells ####
cell_type_b <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE")
cell_type_b <- c("Late-OrthoE", "EI-IE")

# for substraction
genotype_all <- c(
  "homo_SCD_UT",
  "homo_HDR",
  "HDR/SI_Out",
  "HDR/SCD",
  "homo_SCD",
  "SCD/SI_Out",
  "homo_HBD",
  "SI_In/LD",
  "SI_In/SI_In",
  "SI_Out/LD",
  "homo_LD",
  "SI_In/SI_Out",
  "SI_Out/SI_Out",
  "homo_SI_In",
  "homo_SI_Out"
)

## for log2 ratio
genotype_all <- c(
  "homo_SCD_UT",
  "homo_HDR",
  "HDR/SCD",
  "HDR/SI_Out",
  "homo_SCD",
  "SCD/SI_Out",
  #"homo_HBD",
  "SI_In/LD",
  "SI_In/SI_In",
  "homo_SI_In",
  "SI_In/SI_Out",
  "SI_Out/LD",
  "homo_SI_Out",
  "homo_LD",
  "SI_Out/SI_Out"
)


genotype_order_initial <- table_combined %>%
  filter(Genotype_group %in% genotype_all) %>%
  count(Genotype_group) %>%
  filter(n >= 500) %>%
  pull(Genotype_group)

heatmap_data <- table_combined %>%
  filter(
         Genotype_group %in% genotype_order_initial) %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total) %>%
  select(Cell_type, Genotype_group, HBG_status, ratio) %>%
  pivot_wider(names_from = HBG_status, values_from = ratio, values_fill = 0) %>%
  #mutate(ratio_diff = `HBG high` - `HBG low`)
  mutate(ratio_diff = log2(`HBG high` / `HBG low`))

heatmap_data$Cell_type <- factor(heatmap_data$Cell_type, levels = cell_type)

ggplot(heatmap_data %>% filter(Genotype_group %in% genotype_order_initial), aes(x = Cell_type, 
                                                                            y = factor(Genotype_group, levels = rev(genotype_all)), 
                                                                            fill = ratio_diff)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                       midpoint = 0,
                       labels = scales::percent_format(),
                       name = "Ratio Diff\nlog2(High / Low)") +
  geom_text(aes(label = sprintf("%.1f%%", ratio_diff * 100)), size = 3) +
  theme_minimal() +
  xlab("Cell Type") +
  ylab("Genotype") +
  ggtitle("HBG Ratio Difference From All Samples (Cell# >= 500)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", size = 12),
        axis.text.y = element_text(face = "bold", size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10),
        panel.grid = element_blank())

# no numbers
ggplot(heatmap_data %>% filter(Genotype_group %in% genotype_order_initial) %>% filter(Cell_type %in% cell_type_b), aes(x = Cell_type, 
                                                                                y = factor(Genotype_group, levels = rev(genotype_all)), 
                                                                                fill = ratio_diff)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(low = "#08306b", mid = "grey98", high = "#cb181d", 
                       midpoint = 0,
                       labels = scales::percent_format(),
                       name = "Ratio Diff\nlog2(High / Low)") +
  #geom_text(aes(label = sprintf("%.1f%%", ratio_diff * 100)), size = 3) +
  theme_minimal() +
  xlab("Cell Type") +
  ylab("Genotype") +
  ggtitle("HBG Ratio Difference From All Samples (Cell# >= 500)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", size = 12),
        axis.text.y = element_text(face = "bold", size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10),
        panel.grid = element_blank())


ggplot(heatmap_data %>% filter(Genotype_group %in% genotype_order_initial) %>% filter(Cell_type %in% cell_type_b), aes(x = Cell_type, 
                                                                                                                       y = factor(Genotype_group, levels = rev(genotype_all)), 
                                                                                                                       fill = ratio_diff)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(low = "#08306b", mid = "grey98", high = "#cb181d", 
                       midpoint = 0,
                       labels = scales::percent_format(),
                       name = "Ratio Diff\nlog2(High / Low)") +
  #geom_text(aes(label = sprintf("%.1f%%", ratio_diff * 100)), size = 3) +
  theme_minimal() +
  xlab("Cell Type") +
  ylab("Genotype") +
  ggtitle("HBG Ratio Difference From All Samples (Cell# >= 500)") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "bold", size = 12),
        axis.text.y = element_text(face = "bold", size = 12),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10),
        panel.grid = element_blank())
#### D. Stage-resolve dynamics of SI_Out/SI_Out cells reveal distinct maturation trajectories between HBG states ####
cell_type_c <- c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE")

selected_genotypes_c <- c("homo_SCD", "homo_HDR", "homo_SI_In", "SI_In/SI_Out", "SI_Out/SI_Out", "homo_SI_Out")
selected_genotypes_c <- c(
  "homo_HDR",
  "HDR/SI_Out",
  "HDR/SCD",
  "homo_SCD",
  "SCD/SI_Out",
  "homo_HBD",
  "SI_In/LD",
  "SI_In/SI_In",
  "SI_Out/LD",
  "homo_LD",
  "SI_In/SI_Out",
  "SI_Out/SI_Out",
  "homo_SI_In",
  "homo_SI_Out"
)

# ── 1. Compute ratio per treatment (replicates) ───────────────────────────────

plot_data_treat <- table_combined %>%
  filter(Cell_type %in% cell_type_c) %>%
  group_by(treatment, Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(treatment, Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total) %>%
  filter(Genotype_group %in% selected_genotypes_c)  # ← filter AFTER ratio calculated

plot_data_treat$Genotype_group[plot_data_treat$Genotype_group == "homo_HDR" & plot_data_treat$treatment == "R66S-RNP"] <- ""


# ── 2. Compute mean ± SD across treatments ────────────────────────────────────

plot_data_summary <- plot_data_treat %>%
  group_by(Cell_type, Genotype_group, HBG_status) %>%
  summarise(
    mean_ratio = mean(ratio, na.rm = TRUE),
    sd_ratio   = sd(ratio,   na.rm = TRUE),
    se_ratio   = sd_ratio / sqrt(n()),
    .groups    = "drop"
  ) %>%
  mutate(Cell_type      = factor(Cell_type,      levels = cell_type_c),
         Genotype_group = factor(Genotype_group, levels = selected_genotypes_c))

# ── 3. Plot ───────────────────────────────────────────────────────────────────

ggplot((plot_data_summary %>% filter(Genotype_group %in%selected_genotypes_c)),
       aes(x = Cell_type, y = mean_ratio,
           color = HBG_status, group = HBG_status)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  geom_ribbon(aes(ymin  = mean_ratio - sd_ratio,       # shaded SD band
                  ymax  = mean_ratio + sd_ratio,
                  fill  = HBG_status),
              alpha     = 0.15,
              color     = NA) +
  geom_errorbar(aes(ymin = mean_ratio - sd_ratio,      # error bar caps
                    ymax = mean_ratio + sd_ratio),
                width    = 0.2,
                linewidth = 0.4) +
  #scale_y_continuous(limits = c(0, 0.75), expand = c(0, 0)) +
  facet_wrap(~Genotype_group, nrow = 2, scales = "free_y") +
  ylab("Genotype frequency (mean ± SD across treatments)") +
  xlab(NULL) +
  ggtitle("Genotype Frequency Difference Between HBG-high and HBG-low Cells Across Cell States") +
  theme_bw() +
  theme(
    axis.text.x      = element_text(angle = 45, vjust = 1, hjust = 1,
                                    face = "bold", color = "black", size = 12),
    axis.text.y      = element_text(face = "bold", color = "black", size = 12),
    panel.grid.major = element_line(color = "white"),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text       = element_text(face = "bold", size = 11),
    legend.position  = "right",
    legend.title     = element_text(size = 12, face = "bold"),
    legend.text      = element_text(size = 11),
    plot.title       = element_text(size = 14, face = "bold", hjust = 0.5)
  )

## By treatment
selected_genotypes_c_by_treatment <- c("homo_SCD","SI_Out/SI_Out","homo_SI_Out")
selected_genotypes_c_by_treatment <- c(
  #"homo_HDR",
  #"HDR/SI_Out",
  #"HDR/SCD",
  "homo_SCD",
  "SCD/SI_Out",
  "homo_HBD",
  "SI_In/LD",
  "SI_In/SI_In",
  "SI_Out/LD",
  "homo_LD",
  "SI_In/SI_Out",
  "SI_Out/SI_Out",
  "homo_SI_In",
  "homo_SI_Out"
)

selected_genotypes_c_by_treatment <- c("homo_SCD","SI_Out/SI_Out","homo_SI_Out")


plot_data <- table_combined %>%
  filter(Cell_type %in% cell_type_c) %>%
  group_by(treatment, Cell_type, Genotype_group, HBG_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(treatment, Cell_type, HBG_status) %>%
  mutate(total = sum(count),
         ratio = count / total) %>%
  filter(Genotype_group %in% selected_genotypes_c_by_treatment)  


plot_data$Cell_type <- factor(plot_data$Cell_type, levels = cell_type_c)

### R-02 RNP
ggplot((plot_data %>% filter(treatment == "R02-RNP")),
       aes(x = factor(Cell_type, levels = cell_type_c), 
           y = ratio, 
           color = HBG_status, group = HBG_status)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  #scale_y_continuous(limit = c(0, 0.75),expand = c(0, 0)) +
  scale_color_manual(values = c("HBG low"  = "#0AAFF5",
                                "HBG high" = "#F8766D"),
                     name   = "HBG Status") +
  scale_y_continuous(expand = c(0.05, 0),
                     labels = scales::label_number(accuracy = 0.01)) +  # 2 decimal places
  facet_wrap(~factor(Genotype_group, levels = selected_genotypes_c)) +
  ylab("Genotype frequency (fraction)") +
  xlab(NULL) +
  ggtitle("R-02 RNP: Genotype Frequency Difference Between HBG-high and HBG-low Cells Across Cell States") +
  facet_wrap(~factor(Genotype_group, levels = genotype_all), scales = "free_y", ncol = 1) +
  theme_bw() +
  theme(
    axis.text.x   = element_text(angle = 45, vjust = 1, hjust = 1, 
                                 face = "bold", color = "black", size = 12),
    axis.text.y   = element_text(face = "bold", color = "black", size = 12),
    panel.grid.major = element_line(color = "white"),   # keep light grid like image
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text    = element_text(face = "bold", size = 11),
    legend.position = "right",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text   = element_text(size = 11),
    plot.title    = element_text(size = 14, face = "bold", hjust = 0.5)
  )

### R-02 RD
ggplot((plot_data %>% filter(treatment == "R02-RD")),
       aes(x = factor(Cell_type, levels = cell_type_c), 
           y = ratio, 
           color = HBG_status, group = HBG_status)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  #scale_y_continuous(limit = c(0, 0.75),expand = c(0, 0)) +
  scale_color_manual(values = c("HBG low"  = "#0AAFF5",
                                "HBG high" = "#F8766D"),
                     name   = "HBG Status") +
  scale_y_continuous(expand = c(0.05, 0),
                     labels = scales::label_number(accuracy = 0.01)) +  # 2 decimal places
  facet_wrap(~factor(Genotype_group, levels = selected_genotypes_c), nrow = 1) +
  ylab("Genotype frequency (fraction)") +
  xlab(NULL) +
  ggtitle("R-02 RD: Genotype Frequency Difference Between HBG-high and HBG-low Cells Across Cell States") +
  facet_wrap(~factor(Genotype_group, levels = genotype_all), scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x   = element_text(angle = 45, vjust = 1, hjust = 1, 
                                 face = "bold", color = "black", size = 12),
    axis.text.y   = element_text(face = "bold", color = "black", size = 12),
    panel.grid.major = element_line(color = "white"),   # keep light grid like image
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text    = element_text(face = "bold", size = 11),
    legend.position = "right",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text   = element_text(size = 11),
    plot.title    = element_text(size = 14, face = "bold", hjust = 0.5)
  )

### R-66S RNP
ggplot((plot_data %>% filter(treatment == "R66S-RNP")),
       aes(x = factor(Cell_type, levels = cell_type_c), 
           y = ratio, 
           color = HBG_status, group = HBG_status)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  #scale_y_continuous(limit = c(0, 0.75),expand = c(0, 0)) +
  scale_color_manual(values = c("HBG low"  = "#0AAFF5",
                                "HBG high" = "#F8766D"),
                     name   = "HBG Status") +
  scale_y_continuous(expand = c(0.05, 0),
                     labels = scales::label_number(accuracy = 0.01)) +  # 2 decimal places
  facet_wrap(~factor(Genotype_group, levels = selected_genotypes_c), nrow = 1) +
  ylab("Genotype frequency (fraction)") +
  xlab(NULL) +
  ggtitle("R-66S RNP: Genotype Frequency Difference Between HBG-high and HBG-low Cells Across Cell States") +
  facet_wrap(~factor(Genotype_group, levels = genotype_all), scales = "free_y") + #, ncol=1) +
  theme_bw() +
  theme(
    axis.text.x   = element_text(angle = 45, vjust = 1, hjust = 1, 
                                 face = "bold", color = "black", size = 12),
    axis.text.y   = element_text(face = "bold", color = "black", size = 12),
    panel.grid.major = element_line(color = "white"),   # keep light grid like image
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text    = element_text(face = "bold", size = 11),
    legend.position = "right",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text   = element_text(size = 11),
    plot.title    = element_text(size = 14, face = "bold", hjust = 0.5)
  )

### R-66S RD
ggplot((plot_data %>% filter(treatment == "R66S-RD")),
       aes(x = factor(Cell_type, levels = cell_type_c), 
           y = ratio, 
           color = HBG_status, group = HBG_status)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.5) +
  #scale_y_continuous(limit = c(0, 0.75),expand = c(0, 0)) +
  scale_color_manual(values = c("HBG low"  = "#0AAFF5",
                                "HBG high" = "#F8766D"),
                     name   = "HBG Status") +
  scale_y_continuous(expand = c(0.05, 0),
                     labels = scales::label_number(accuracy = 0.01)) +  # 2 decimal places
  facet_wrap(~factor(Genotype_group, levels = selected_genotypes_c), nrow = 1) +
  ylab("Genotype frequency (fraction)") +
  xlab(NULL) +
  ggtitle("R-66S RD: Genotype Frequency Difference Between HBG-high and HBG-low Cells Across Cell States") +
  facet_wrap(~factor(Genotype_group, levels = genotype_all), scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x   = element_text(angle = 45, vjust = 1, hjust = 1, 
                                 face = "bold", color = "black", size = 12),
    axis.text.y   = element_text(face = "bold", color = "black", size = 12),
    panel.grid.major = element_line(color = "white"),   # keep light grid like image
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text    = element_text(face = "bold", size = 11),
    legend.position = "right",
    legend.title  = element_text(size = 12, face = "bold"),
    legend.text   = element_text(size = 11),
    plot.title    = element_text(size = 14, face = "bold", hjust = 0.5)
  )
#### E. Unique genotypes overlapped between HBG-high and HBG-low cells ####
summary_d <- table_combined %>%
  filter(treatment != "UT") %>%
  filter(Cell_type %in% cell_type) %>%
  filter(Genotype_group %in% genotype_mm) %>%
  group_by(treatment, Cell_type, HBG_status, Genotype) %>%
  summarise(count = n())


plot_venn_overlap <- function(df, treat, ct) {
  sub <- df %>% filter(treatment == treat, Cell_type == ct)
  
  low  <- sub %>% filter(HBG_status == "HBG low")  %>% pull(Genotype) %>% unique()
  high <- sub %>% filter(HBG_status == "HBG high") %>% pull(Genotype) %>% unique()
  
  ggVennDiagram(list("HBG low" = low, "HBG high" = high),
                label_alpha    = 100,
                label          = "count",
                category.names = "") +
    scale_fill_gradient(low = "lightblue", high = "orange") +
    ggtitle(ct) +
    theme(plot.title    = element_text(hjust = 0.5, face = "bold", size = 11),
          legend.position = "none")
}

# ── 2. For each treatment, build one plot per Cell_type, combine with patchwork ─

treatments  <- c("R02-RNP", "R02-RD", "R66S-RNP", "R66S-RD")
cell_types  <- unique(summary_d$Cell_type)

treatment_plots <- map(treatments, function(treat) {
  
  # one venn per cell type
  venn_list <- map(cell_types, ~ plot_venn_overlap(summary_d, treat, .x))
  
  # combine cell type venns into one row
  wrap_plots(venn_list, nrow = 1) +
    plot_annotation(
      title = treat,
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
    )
})

wrap_plots(treatment_plots, ncol = 1) +
  plot_annotation(
    title   = "Genotype Overlap: HBG Low vs HBG High",
    subtitle = paste0("Genotype group: ", paste(genotype_mm, collapse = ", ")),
    theme   = theme(
      plot.title    = element_text(hjust = 0.5, face = "bold", size = 16),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey40")
    )
  )


#### E. Expression of stress-response genes across erythroid states ###

################## Supp Tables ################
# Cell types
View(table_3rd %>%
  group_by(treatment, Cell_type) %>%
  count())

# EI-IE 
View(table_genotype_comp %>%
  filter(Cell_type == 'EI-IE') %>%
  group_by(Group) %>%
  count())


ggplot(subset(table_3rd, subset = (Genotype_group == "homo_SI_Out")), aes(x = Normalized_alpha, y = Normalized_HBG)) +
  geom_point() +
  stat_cor(method = "pearson") +
  xlim(50,4000) +
  ylim(50,4000) 


table_3rd %>%
  filter(treatment == 'UT') %>%
  group_by(Day) %>%
  summarize(mean_Normalized_HBG = mean(Normalized_HBG, na.rm = TRUE)) %>%
  arrange(mean_Normalized_HBG)

table_3rd %>%
  filter(treatment == 'UT') %>%
  group_by(Day) %>%
  summarize(mean_ratio = mean(alpha)/mean(HBG)) %>%
  arrange(mean_ratio)

## Supp Table 1
table_each_sample <- table_3rd %>% 
  group_by(Day, treatment) %>%
  count()
  

## Supp Table 2
table_each_sample2 <- table_3rd %>% 
  group_by(Day, treatment, Cell_type) %>%
  count()


table_each_sample3 <- table_3rd %>% 
  group_by(treatment, Cell_type) %>%
  count()

################## T Single-cell Base Editing #########
#table_TBE <- read.csv(file = "/Users/mingmingcao/Desktop/scRNAseq/scT/Transcriptome/scT/scT_data_all_meta_data_annotated_genotyped.csv")
table_TBE <- read.csv(file = "/Users/mingmingcao/Desktop/scRNAseq/scT/Transcriptome/scT/scT_data_all_meta_data_annotated_updated260512.csv")

genotype_colors <- c(
  "homo_NS1"        = "#F8766D",   # coral/salmon
  "NS1/NS3"         = "#F5A623",   # orange
  "B2M-null"        = "#B0B0B0",   # dark grey
  "NS1/WT"          = "#d3cd5e",   # yellow
  "BE_BS/NS1"       = "#C8E050",   # yellow-green
  "NS1/Non-specific"= "#7DD3E0",  # light blue
  "BE_OT/NS1"       = "#5B5EA6",  # purple
  "NS1/NS2"         = "#9B59B6",  # violet
  "homo_NS3"        = "#E88EBF",  # pink
  "homo_WT (Mock)"  = "#4A90D9", 
  "homo_WT"         = "#4A90D9"  # blue
)

plot_data <- table_TBE %>%
  filter(!is.na(Genotype_group)) %>%
  filter(Genotype_group %in% names(genotype_colors)) %>%
  filter(celltype != "Unhealthy") %>%
  filter(orig.ident == "Edited") %>%
  count(celltype, Genotype_group) %>%
  group_by(celltype) %>%
  mutate(freq = n / sum(n) * 100)


# Keep only colors for genotypes present in your data
present_genotypes <- unique(plot_data$Genotype_group)
genotype_colors <- genotype_colors[names(genotype_colors) %in% present_genotypes]

# Order genotype groups: homo_NS1 at bottom, homo_WT at top (like your figure)
genotype_order <- c("homo_NS1", "NS1/NS3", "B2M-null", "NS1/WT",
                    "BE_BS/NS1", "doublet", "NS1/Non-specific",
                    "BE_OT/NS1", "NS1/NS2", "homo_NS3", "homo_WT", "Others")
genotype_order <- genotype_order[genotype_order %in% present_genotypes]

plot_data$Genotype_group <- factor(plot_data$Genotype_group, levels = rev(genotype_order))

# Plot
ggplot(plot_data, aes(x = celltype, y = freq, fill = Genotype_group)) +
  geom_bar(stat = "identity", width = 0.7, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = genotype_colors) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 101)) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 11),
    axis.title = element_text(face = "bold", size = 14),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    axis.line = element_line(linewidth = 0.6),
    plot.margin = margin(10, 10, 10, 20)
  ) +
  labs(x = "Cell Type", y = "Frequency%")

ggsave("genotype_by_celltype_stacked.pdf", width = 10, height = 6)



## Cell type vs frequency 
celltype_colors <- c(
  "CD4 Activated 1"   = "#F8766D",   # coral/salmon
  "CD4 Activated 2"   = "#F5A623",   # orange
  "CD4 Resting 1"     = "#FFE040",   # yellow
  "CD4 Resting 2"     = "#C8E050",   # yellow-green
  "CD8 Activated 1"   = "#4A90D9",   # blue
  "CD8 Activated 2"   = "#7DD3E0",   # light blue
  "CD8 Activated 3"   = "#5B5EA6",   # purple
  "CD8 Proliferating" = "#9B59B6",   # violet
  "GD T cells"        = "#E88EBF",   # pink
  "NK cells"          = "#B0B0B0",   # grey
  "Proliferating"     = "#A8D5A2",   # light green
  "Treg"              = "#D4A843"    # golden
)

# Edited cells - excluding homo_WT
# Edited cells - only homo_NS1 and NS1/NS3
edited_data <- table_TBE %>%
  filter(!is.na(Genotype_group)) %>%
  filter(Genotype_group %in% names(genotype_colors)) %>%
  filter(!Genotype_group %in% c("B2M-null", "NS1/WT", "BE_BS/NS1", "homo_WT",
                                "NS1/Non-specific", "BE_MS/NS1", "NS1/NS2",
                                "homo_NS3", "BE_OT/NS1")) %>%
  filter(celltype != "Unhealthy") %>%
  filter(orig.ident == "Edited")

# Update downstream accordingly

# Unedited cells - homo_WT only
unedited_data <- table_TBE %>%
  filter(!is.na(Genotype_group)) %>%
  filter(Genotype_group != "B2M-null") %>%
  filter(celltype != "Unhealthy") %>%
  filter(orig.ident == "UT")  # change to your actual unedited label

unedited_data$Genotype_group <- "homo_WT (Mock)"


genotype_order <- c(
  "homo_WT (Mock)",
  "homo_WT",
  "BE_OT/NS1",
  "NS1/WT",
  "NS1/NS3",
  "BE_BS/NS1",
  "NS1/Non-specific",
  "NS1/NS2",
  "homo_NS1",
  "homo_Non-specific",
  "homo_NS3",
  "homo_BE_BS",
  "B2M-null"
)

# Combine and calculate frequency
plot_data <- bind_rows(edited_data, unedited_data) %>%
  count(celltype, Genotype_group) %>%
  group_by(Genotype_group) %>%
  mutate(freq = n / sum(n) * 100)

plot_data$Genotype_group <- factor(plot_data$Genotype_group, levels = genotype_order)


plot_data$Genotype_group <- factor(plot_data$Genotype_group, levels = genotype_order)

# Plot
ggplot(plot_data, aes(x = Genotype_group, y = freq, fill = celltype)) +  # swapped fill
  geom_bar(stat = "identity", width = 0.7, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = celltype_colors) +  # use your celltype color palette
  scale_y_continuous(expand = c(0, 0), limits = c(0, 101)) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 11),
    axis.title = element_text(face = "bold", size = 14),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    axis.line = element_line(linewidth = 0.6),
    plot.margin = margin(10, 10, 10, 20)
  ) +
  labs(x = "Genotype", y = "Frequency%")



### 
# Filter only CD4 and CD8 cell types
plot_data_filtered <- plot_data %>%
  filter(grepl("CD4|CD8", celltype))

# Order cell types
celltype_order <- c(
  "CD4 Activated 1", "CD4 Activated 2", "CD4 Resting 1", "CD4 Resting 2",
  "CD8 Activated 1", "CD8 Activated 2", "CD8 Activated 3", "CD8 Proliferating"
)
plot_data_filtered$celltype <- factor(plot_data_filtered$celltype, levels = celltype_order)

# Plot
ggplot(plot_data_filtered, aes(x = celltype, y = freq, fill = Genotype_group)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = genotype_colors) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 11),
    axis.title = element_text(face = "bold", size = 14),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    axis.line = element_line(linewidth = 0.6),
    plot.margin = margin(10, 10, 10, 20)
  ) +
  labs(x = "Cell Type", y = "Frequency%")




# FOR PLOTTING — filter CD4/CD8 only (keep as is)
plot_data_filtered <- plot_data %>%
  filter(grepl("CD4|CD8", celltype)) %>%
  mutate(celltype_combined = case_when(
    grepl("CD4 Activated", celltype)     ~ "CD4 Activated",
    grepl("CD4 Resting", celltype)       ~ "CD4 Resting",
    grepl("CD8 Activated", celltype)     ~ "CD8 Activated",
    #grepl("CD8 Proliferating", celltype) ~ "CD8 Proliferating",
    TRUE ~ celltype
  )) %>%
  group_by(Genotype_group, celltype_combined) %>%
  summarise(freq = sum(freq), .groups = "drop")



# Order combined cell types
celltype_order <- c("CD4 Activated", "CD4 Resting", "CD8 Activated", "CD8 Proliferating")
plot_data_filtered$celltype_combined <- factor(plot_data_filtered$celltype_combined, levels = celltype_order)

# Plot
ggplot(plot_data_filtered, aes(x = celltype_combined, y = freq, fill = Genotype_group)) +
  geom_bar(stat = "identity", position = "dodge", width = 0.7, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = genotype_colors) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 11),
    axis.title = element_text(face = "bold", size = 14),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    axis.line = element_line(linewidth = 0.6),
    plot.margin = margin(10, 10, 10, 20)
  ) +
  labs(x = "Cell Type", y = "Frequency%")



## With stats test

celltypes_to_test <- c("CD4 Activated", "CD4 Resting", "CD8 Activated")
genotypes_to_test <- c("homo_NS1", "NS1/NS3")
genotype_order    <- c("homo_WT (Mock)", "homo_NS1", "NS1/NS3")

# FIX 1: relabel unedited BEFORE bind_rows
unedited_data$Genotype_group <- "homo_WT (Mock)"

# FIX 2: calculate frequency out of ALL celltypes first, then filter
plot_data_filtered <- bind_rows(edited_data, unedited_data) %>%
  filter(Genotype_group %in% genotype_order) %>%
  count(celltype, Genotype_group) %>%
  group_by(Genotype_group) %>%
  mutate(freq = n / sum(n) * 100) %>%  # denominator = total cells per genotype
  filter(grepl("CD4|CD8", celltype)) %>%
  mutate(celltype_combined = case_when(
    grepl("CD4 Activated", celltype)     ~ "CD4 Activated",
    grepl("CD4 Resting", celltype)       ~ "CD4 Resting",
    grepl("CD8 Activated", celltype)     ~ "CD8 Activated",
    TRUE ~ "Other"
  )) %>%
  filter(celltype_combined != "Other") %>%
  group_by(Genotype_group, celltype_combined) %>%
  summarise(freq = sum(freq), .groups = "drop")

# FIX 3: raw_counts also from same bind_rows with correct label
raw_counts <- bind_rows(edited_data, unedited_data) %>%
  filter(Genotype_group %in% genotype_order) %>%
  mutate(celltype_combined = case_when(
    grepl("CD4 Activated", celltype)     ~ "CD4 Activated",
    grepl("CD4 Resting", celltype)       ~ "CD4 Resting",
    grepl("CD8 Activated", celltype)     ~ "CD8 Activated",
    TRUE ~ "Other"
  )) %>%
  count(Genotype_group, celltype_combined)

# Verify mock is present
print(unique(raw_counts$Genotype_group))

mock_counts <- raw_counts %>%
  filter(Genotype_group == "homo_WT (Mock)")

results <- expand.grid(
  Genotype = genotypes_to_test,
  Celltype = celltypes_to_test,
  stringsAsFactors = FALSE
) %>%
  rowwise() %>%
  mutate(
    p_value = {
      geno_counts <- raw_counts %>%
        filter(Genotype_group == Genotype)
      
      mock_in  <- mock_counts$n[mock_counts$celltype_combined == Celltype]
      mock_out <- sum(mock_counts$n[mock_counts$celltype_combined != Celltype])
      geno_in  <- geno_counts$n[geno_counts$celltype_combined == Celltype]
      geno_out <- sum(geno_counts$n[geno_counts$celltype_combined != Celltype])
      
      if (length(mock_in) == 0) mock_in <- 0
      if (length(geno_in) == 0) geno_in <- 0
      
      mat <- matrix(c(mock_in, mock_out, geno_in, geno_out), nrow = 2)
      fisher.test(mat)$p.value
    }
  ) %>%
  ungroup() %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    significance = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

# Join significance and set factor order
plot_data_filtered <- plot_data_filtered %>%
  left_join(results, by = c("Genotype_group" = "Genotype", "celltype_combined" = "Celltype")) %>%
  mutate(significance = ifelse(is.na(significance), "", significance))

plot_data_filtered$Genotype_group    <- factor(plot_data_filtered$Genotype_group, levels = genotype_order)
plot_data_filtered$celltype_combined <- factor(plot_data_filtered$celltype_combined, levels = celltypes_to_test)

ggplot(plot_data_filtered, aes(x = Genotype_group, y = freq, fill = Genotype_group)) +
  geom_bar(stat = "identity", width = 0.7, color = "white", linewidth = 0.2) +
  geom_text(aes(label = significance, y = freq + 1), size = 5) +
  scale_fill_manual(values = genotype_colors) +
  facet_wrap(~ celltype_combined, scales = "free_y", nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 11),
    axis.title = element_text(face = "bold", size = 14),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    axis.line = element_line(linewidth = 0.6),
    strip.text = element_text(face = "bold", size = 11),
    plot.margin = margin(10, 10, 10, 20)
  ) +
  labs(x = "Genotype", y = "Frequency%")
############ FUNCTIONS ##############
nmean <- function(x) {
  -1*mean(x) 
}

nmedian <- function(x) {
  -1*median(x) 
}


fun_mean <- function(x){
  return(data.frame(y=mean(x),label=mean(x,na.rm=T)))}

show_col(pal_d3()(10))
pal_d3()
pal_locuszoom()



composition_orthoE <- table_3rd %>% 
  filter(Cell_type %in% c("Early-OrthoE","Mid-OrthoE","Late-OrthoE","EI-IE")) %>%
  group_by(treatment, Cell_type) %>%
  count()


########## REVISION ##########
########## 1.HBB fraction to total transcript #########

## Fraction of library remaining after HBB exclusion
table_3rd <- table_3rd %>%
  mutate("Frac_noHBB" = nCount_noHBB / nCount_RNA)

## Mean +/- SD by cell type
summary_Frac_noHBB_by_celltype <- table_3rd %>%
  group_by(Cell_type) %>%
  summarise("n" = sum(!is.na(Frac_noHBB)),
            "Mean" = mean(Frac_noHBB, na.rm = TRUE),
            "SD" = sd(Frac_noHBB, na.rm = TRUE),
            "Median" = median(Frac_noHBB, na.rm = TRUE),
            "Min" = min(Frac_noHBB, na.rm = TRUE),
            "Max" = max(Frac_noHBB, na.rm = TRUE),
            .groups = "drop") %>%
  mutate("Mean_SD" = paste0(round(Mean, 3), " ± ", round(SD, 3)))
summary_Frac_noHBB_by_celltype$Cell_type <- factor(
  summary_Frac_noHBB_by_celltype$Cell_type,
  levels = cell_type
)
summary_Frac_noHBB_by_celltype <- summary_Frac_noHBB_by_celltype %>%
  arrange(Cell_type)
summary_Frac_noHBB_by_celltype