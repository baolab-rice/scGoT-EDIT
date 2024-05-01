library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpmisc)
library(ggsignif)
library(ggalluvial)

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
table_3rd <- read.csv(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/HBBs/20240227_HBB_raw_count_in_data_all.csv", header = TRUE)

table_3rd <- table_3rd %>%
  mutate("HBB_HBD" = HBB + HBD) %>%
  mutate("HBB_HBG" = HBB + HBG1 + HBG2) %>%
  mutate("beta" = HBB + HBD + HBG1 + HBG2) %>%
  mutate("alpha" = HBA1 + HBA2) %>%
  mutate("HBG" = HBG1 + HBG2) %>%
  mutate("Normalized_HBG1" = log(HBG1/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBG2" = log(HBG2/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBG" = log(HBG/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBB" = log(HBB/nCount_RNA*10000+1)) %>%
  mutate("Normalized_HBD" = log(HBD/nCount_RNA*10000+1)) %>%
  mutate("Normalized_alpha" = log(alpha/nCount_RNA*10000+1)) %>%
  mutate("Normalized_beta" = log((HBB+HBD+HBG)/nCount_RNA*10000+1)) %>%
  mutate("Ratio_A2B" = Normalized_alpha/Normalized_beta) %>%
  mutate("A2B_Ratio" = alpha/beta) %>%
  mutate("Normalized_A2B_Ratio" = log(alpha/beta))

cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11")
comparisons = list(c("HBB", "alpha"),c("HBB_HBD", "alpha"), c("HBB_HBG", "alpha"),c("beta", "alpha"))
genotype_groups = c("homo_SCD","homo_SI_In","homo_HDR",
                   "SI_In/SI_Out","homo_SI_Out","NULL/NULL","SI_Out/SI_Out",
                   "HDR/SI_Out","HDR/SCD", "SI_In/SI_In","HDR/SI_In","SCD/SI_Out",
                    "SCD/SI_In","multi","LD/SI_Out","LD/LD","homo_HBD",
                    "LD/SI_In","HBD/SI_In","HBD/SI_Out","LD/LD")


################# A/BDG before Cluster 11 appears #################
# UTs homo_SCD_UT across cell types 
table_subset <- subset(table_3rd, treatment == "UT")
table_subset <- subset(table_subset, Genotype_group == "homo_SCD_UT")
table_subset <- subset(table_subset, Cell_type %in% cell_type)

ggplot(table_subset, aes(x=Normalized_HBB, y=Normalized_alpha, color=Cell_type)) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm, aes(fill = Cell_type)) + 
  theme_bw() +
  xlim(3,8) + 
  ylim(2,8) + 
  #  stat_poly_line() +
  #  stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n"))) +
  ggtitle("UT") +
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11")), 
             nrow = 4,
             ncol = 2)

# Counts PDF 11x10 landscape
ggplot(table_subset, aes(x=HBB, y=alpha, color=Cell_type)) + 
  geom_point(size = 1, shape = 1) +
  geom_smooth(method = lm, aes(fill = Cell_type)) + 
  theme_bw() +
  xlim(0,6000) + 
  ylim(0,2000) + 
    stat_poly_line() +
    stat_poly_eq(use_label(c("eq", "adj.R2", "f", "p", "n")),color="black") +
  ggtitle("UT") +
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11")), 
             nrow = 4,
             ncol = 2)

# ProE: y=-115 + 0.318x
# BasoE: y = -85.7 + 0.335x
# Early-PolyE: 48.6 + 0.284x
# Late-PolyE: 201 + 0.235x
# Early-OrthoE: -32.8 + 0.316x
# Mid-OrthoE: 134+0.249x
# late-OrthoE:438+0.193x
# c11 165+0.223x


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
        facet_wrap(~factor(Genotype_group, c("homo_HDR","homo_HBD","homo_SCD","HDR/SCD","homo_SI_In","HDR/SI_In",
                                             "HBD/SI_In","SCD/SI_In","SI_In/SI_In","HDR/SI_Out","HBD/SI_Out","SCD/SI_Out",
                                             "SI_Out/SI_Out","LD/SI_Out","LD/LD","homo_SI_Out","LD/LD","NULL/NULL",
                                             "SI_In/SI_Out","LD/SI_In")), 
                   nrow = 4,
                   ncol = 6)
      
      filename <- paste("scHBB_3rd_",i,"_HBB_vs_alpha_20240315.png",sep='')
      
      ggsave(file = filename,
             path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
             dpi = 300,
             device = 'png',
             width = 3200,
             height = 2400,
             units = 'px')
      
}
      
#      ggplot(table_subset, aes(x=treatment, y=beta/alpha, color=treatment)) + 
#        geom_violin() +
#        geom_jitter(height = 0, width = 0.25, size = 0.3) +
#        theme_bw() +
#        theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) + 
#        ylim(0,10) + 
#        facet_wrap(~factor(Genotype_group, c("homo_HDR","homo_HBD","homo_SCD","HDR/SCD","homo_SI_In","HDR/SI_In",
#                                             "HBD/SI_In","SCD/SI_In","SI_In/SI_In","HDR/SI_Out","HBD/SI_Out","SCD/SI_Out",
#                                             "SI_Out/SI_Out","LD/SI_Out","LD/LD","homo_SI_Out","LD/LD","NULL/NULL"
#                                             "SI_In/SI_Out","LD/SI_In","LD/SI_Out")), 
#                   nrow = 6)
#      
#      #facet_wrap(~factor(Genotype_group, c("homo_HDR","homo_HBD","homo_SCD","HDR/SCD",
#       #                                    "homo_SI_In","HDR/SI_In","HBD/SI_In","SCD/SI_In",
#        #                                   "SI_In/SI_In","HDR/SI_Out","HBD/SI_Out","SCD/SI_Out",
#         #                                  "homo_SI_Out","SI_Out/SI_Out","SI_In/SI_Out","multi",
#          #                                 "LD/LD","LD/SI_In","LD/SI_Out","NULL/NULL"))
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

genotype_groups = c("SI_Out/SI_Out","LD/SI_Out","LD/LD","homo_SI_Out","LD/LD","NULL/NULL")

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
    facet_wrap(~factor(Genotype_group, c("SI_Out/SI_Out","LD/SI_Out","LD/LD","homo_SI_Out","LD/LD","NULL/NULL")), 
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
genotype_groups = c("SI_In/SI_In","homo_SI_In","SI_Out/SI_Out","homo_SI_Out")
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11")
abs <- c(-115, 0.318, -85.7, 0.335, 48.6, 0.284, 201, 0.235, -32.8, 0.316, 134, 0.249, 438, 0.193, 165, 0.223)
# genotype group less 500 cells were removed
# vs alpha
j = 1
for (i in cell_type){
  table_subset <- subset(table_3rd, subset = Cell_type == i)
  table_subset <- subset(table_subset, Genotype_group %in% genotype_groups)
  
  ggplot(table_subset, aes(x=HBB, y=alpha, color = Genotype_group)) + 
    geom_point(size = 1, shape = 1) +
    geom_smooth(method = lm) + 
    #geom_abline(intercept = abs[j], slope = abs[j+1], color = "#00A087", linewidth = 1 ) +
    xlim(0,6000) + 
    ylim(0,2000) + 
    #ggtitle(i) +
    facet_wrap(~factor(Genotype_group, c("SI_In/SI_In","homo_SI_In","SI_Out/SI_Out","homo_SI_Out")), 
               ncol = 4) +
    scale_color_manual(values = c("#F39B7F","#3C5488","#F39B7F","#3C5488")) + 
    xlab("HBB") + 
    ylab("HBA")

    #theme(panel.grid.major = element_blank(),
    #      panel.grid.minor = element_blank())
    
  
  filename <- paste("scHBB_3rd_",i,"_SI_HBB_vs_alpha_20240414.pdf",sep='')
  
  ggsave(file = filename,
         path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
         dpi = 300,
         device = 'pdf',
         width = 3000,
         height = 500,
         units = 'px')
  
  j = j+2
  
}


# ProE: y=-115 + 0.318x
# BasoE: y = -85.7 + 0.335x
# Early-PolyE: 48.6 + 0.284x
# Late-PolyE: 201 + 0.235x
# Early-OrthoE: -32.8 + 0.316x
# Mid-OrthoE: 134+0.249x
# late-OrthoE:438+0.193x
# c11 165+0.223x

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
                                         "LD/LD","LD/SI_In","LD/SI_Out","NULL/NULL")), 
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
                                         "LD/LD","LD/SI_In","LD/SI_Out","NULL/NULL")),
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
table_3rd <- subset(table_3rd, Cell_type %in% c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11"))
data_subset <- subset(table_3rd, subset = seurat_clusters == "12")

data_subset$Genotype_group = with(data_subset, reorder(Genotype_group, Normalized_HBB, nmedian))
color_HBG_low <- c("#F39B7F",
                   "#91D1C2",
                   "#00A087",
                   "#F39B7F",
                   "#91D1C2",
                   "#00A087",
                   "#F39B7F",
                   "#91D1C2",
                   "#3C5488",
                   "#91D1C2",
                   "#F39B7F",
                   "#3C5488",
                   "#3C5488",
                   "#00A087")
ggplot(subset(data_subset, !(Genotype_group %in% c("HBD/LI",
                                                   "LD/SCD",
                                                   "LD/SI_In",
                                                   "HBD/LD",
                                                   "HDR/LI",
                                                   "HDR/LD",
                                                   "LD/LD",
                                                   "NULL/NULL",
                                                   "HBD/SI_Out",
                                                   "multi",
                                                   "HBD/SCD",
                                                   "LD/SI_In",
                                                   "homo_SI_Out",
                                                   "HDR/LI",
                                                   "homo_LD"))), 
       aes(x = Genotype_group, y = Ratio_A2B, fill = Genotype_group)) + 
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1) + 
  scale_fill_manual(values=color_HBG_low) +
  #scale_color_manual(values="#555555") +
  ylim(0.75,1.25) + # 4-9 for normalized HBB; 0-9 for normalized HBG; 0.75-1.25 for A/BDG ratio
  #geom_jitter(height = 0, width = 0.25, size = 0.3, color = "#555555") +
  #stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
  #             geom = "crossbar", width = 0.5, color = "#555555") + 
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
table_3rd <- subset(table_3rd, Cell_type %in% c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11"))
data_subset <- subset(table_3rd, subset = seurat_clusters == "13")


nmedian <- function(x) {
  -1*median(x) 
}

data_subset$Genotype_group = with(data_subset, reorder(Genotype_group, Normalized_HBB, nmedian))

table <- data_subset %>%
  group_by(Genotype_group) %>%
  tally()
color_HBG_high <- c("#00A087",
                    "#F39B7F",
                    "#F39B7F",
                    "#91D1C2",
                    "#F39B7F",
                    "#91D1C2",
                    "#00A087",
                    "#3C5488",
                    "#00A087",
                    "#3C5488",
                    "#3C5488",
                    "#F39B7F",
                    "#3C5488",
                    "#3C5488",
                    "#DBDBDB"
)
ggplot(subset(data_subset, !(Genotype_group %in% c("LD/SCD",
                                                   "HBD/LD",
                                                   "LI/SI_In",
                                                   "HDR/LD",
                                                   "LI/SI_Out",
                                                   "HBD/SCD",
                                                   "homo_LI",
                                                   "LD/SI_Out",
                                                   "HBD/HDR",
                                                   "multi",
                                                   "HBD/SI_Out",
                                                   "LD/SI_In",
                                                   "HBD/SI_In",
                                                   "homo_LD"))), 
       aes(x = Genotype_group, y = Normalized_HBB, fill = Genotype_group)) + 
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1) + 
  scale_fill_manual(values=color_HBG_high) +
  ylim(4,9) + # 4-9 for normalized HBB; 0-9 for normalized HBG; 0.75-1.25 for A/BDG ratio
  #geom_jitter(height = 0, width = 0.25, size = 0.3, color = "black") +
  #stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
  #             geom = "crossbar", width = 0.5, color = "#555555") + 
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
table_3rd <- subset(table_3rd, Cell_type %in% c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11"))
table_3rd$Cell_type <- factor(table_3rd$Cell_type, levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11"))

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-1_119:120"), aes(x = Cell_type, y = Normalized_HBG, color = Cell_type, fill = Cell_type)) + 
  geom_violin(color="black") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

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
subset_SI$Cell_type <- factor(subset_SI$Cell_type, levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "11"))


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
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11")), 
             nrow = 4,
             ncol = 2)
  
ggplot(data_subset, aes(x = Genotype_group, y = log(HBB/nCount_RNA), color=Genotype_group)) + 
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5, color = "black") + 
  ylim(-5,0) + 
  theme_bw() + 
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11")), 
             nrow = 4,
             ncol = 2)

ggplot(data_subset, aes(x = Genotype_group, y = log(HBB/nCount_RNA), color=Genotype_group)) + 
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  stat_summary(fun.y = mean, fun.ymin = mean, fun.ymax = mean,
               geom = "crossbar", width = 0.5, color = "black") + 
  ylim(-5,0) + 
  theme_bw() + 
  facet_wrap(~factor(Cell_type, c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11")), 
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
                   "11")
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
                              "11")) %>%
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
  filter(Genotype_group == "NULL/NULL") %>%
  group_by(orig.ident) %>%
  tally()

metadata_all %>%
  filter(treatment == "UT") %>%
  group_by(orig.ident) %>%
  tally()
  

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

######## HBG induction rate ##########
# To determine HBG1 and HBG2 levels
## Normalized_HBG1 == 2
ggplot(subset(table_3rd, treatment == "UT"), aes(x = Cell_type, y = Normalized_HBG1)) +
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3)

## Normalized_HBG1 == 2
ggplot(subset(table_3rd, treatment == "UT"), aes(x = Cell_type, y = Normalized_HBG2)) +
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3)

cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11")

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

#### HBG induction limitation
ggplot(table_3rd, aes(x=Genotype_group, y=Normalized_HBG)) + 
  geom_jitter() +
  geom_boxplot() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  facet_wrap(~Cell_type, 
             nrow = 2)


#### Average expression 

  geom_signif(comparisons = list(c("11", "Early-OrthoE")),
            map_signif_level=function(p) sprintf("***  p = %.2g", p),
            tip_length = 0) +
  geom_signif(comparisons = list(c("11","Mid-OrthoE")),
              map_signif_level=function(p) sprintf("***  p = %.2g", p),
              y_position = 9.3, tip_length = 0, vjust=0.4) +

data_subset <- subset(table_3rd, subset = Cell_type %in% c("11", "Early-OrthoE", "Mid-OrthoE"))
data_subset$Cell_type = with(data_subset, reorder(Cell_type, Normalized_HBB, median))

# compute one way anova
res.aov <- aov(Normalized_alpha ~ Cell_type, data = data_subset)
summary(res.aov)
TukeyHSD(res.aov)

ggplot(data_subset, aes(x = Cell_type, y = Normalized_A2B_Ratio, fill = Cell_type)) +
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1) + 
  scale_fill_manual(values=c("#FC41C1", "#18B3B7", "#1395FF")) +
  #stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
  #             geom = "crossbar", width = 0.5, color = "#555555") + 
  geom_signif(comparisons = list(c("11", "Early-OrthoE")),
              map_signif_level=function(p) sprintf("***  p = %.2g", p),
              tip_length = 0,
              test = "t.test") +
  geom_signif(comparisons = list(c("11","Mid-OrthoE")),
              map_signif_level=function(p) sprintf("***  p = %.2g", p),
              y_position = 9.3, tip_length = 0, vjust=0.4,
              test = "t.test") +
  geom_signif(comparisons = list(c("Early-OrthoE","Mid-OrthoE")),
              map_signif_level=function(p) sprintf("***  p = %.2g", p),
              test = "t.test") +
  ylim(0,5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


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

# median alpha/BDG 0.9071567, 0.3398548, 0.3637192
# median log10 -0.097, -1.079, -1.011
# mean alpha/BDG 1.683406-0.2262, 0.4364051, 0.5850747

ggplot(data_subset, aes(x = Cell_type, y = log10(A2B_Ratio), fill = Cell_type)) +
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1) + 
  scale_fill_manual(values=c("#FC41C1", "#18B3B7", "#1395FF")) +
  ylim(-2.5,2.5) +
  #stat_summary(fun.y = mean, geom="point",colour="darkred", size=3) +
  #stat_summary(fun.data = mean, geom="text", vjust=-0.7) + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/C11/20240420_boxplot_beta_vs_alpha.pdf',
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

table_3rd_PTC <- table_3rd %>% 
  mutate(PTC = case_when(grepl("homo_SI_Out-1_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-1 (NS19)",
                         grepl("homo_SI_Out-10_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-10 (NS16)",
                         grepl("homo_SI_Out-19_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-19 (NS13)",
                         grepl("homo_SI_Out-26_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-26 (NS14)",
                         grepl("homo_SI_Out\\+1_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out+1 (NS23)",
                        # grepl("homo_SI_Out-13_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-13 (NS15)",
                         grepl("homo_SI_Out-2_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-2 (NS22)",
                         grepl("homo_SI_Out-5_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-5 (NS21)",
                         grepl("homo_SI_Out-8_", Genotype, ignore.case = TRUE) ~ "homo_SI_Out-8 (NS20)",
                         grepl("homo_SCD_UT", Genotype, ignore.case = TRUE) ~ "homo_SCD_UT"
                         )) %>%
  drop_na(PTC)

table_3rd_PTC$PTC = with(table_3rd_PTC, reorder(PTC, Normalized_HBB, median))
ggplot(table_3rd_PTC, aes(x = PTC, y = Normalized_HBB, fill = PTC)) +
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1,na.rm = TRUE) + 
  scale_fill_manual(values=c("#3C5488","#3C5488","#3C5488","#3C5488",
                             "#E64B35","#E64B35","#E64B35","#E64B35",
                             "#00A087"
  )) +
  ylim(3.5,8.5) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill=NA,colour = "black", size=1))


## Hetero PTCs
table_genotype_PTC <- read.csv(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/Genotyping/Results/20240425_cat_genotype_PTC.csv", header = TRUE)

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
  geom_boxplot(color = "black",outlier.colour = "black",notchwidth = 1,na.rm = TRUE) + 
  scale_fill_manual(values = c("#DBDBDB","#DBDBDB","#DBDBDB","#DBDBDB",
                      "#DBDBDB","#DBDBDB","#DBDBDB","#DBDBDB",
                      "#DBDBDB","#DBDBDB","#DBDBDB","#DBDBDB",
                      "#DBDBDB","#DBDBDB","#DBDBDB","#DBDBDB")) +
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  ylim(0,1) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

################## Genotype composition ###############
  
table_all_genotype <- read.csv(file = "/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Tables/20240425_data_all_metadata_genotyped_annotated_with_days.csv", header = TRUE)
  
  
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE","11")
genotypes_more_than_100 <- c("HBD/SI_In","SCD/SI_In","HDR/SCD","HBD/HDR","HDR/SI_In",
                  "SI_In/SI_In","homo_HDR","homo_SCD",
                  "homo_HBD","HBD/SI_Out","homo_SI_In","HDR/SI_Out",
                  "LD/SI_In","SCD/SI_Out","SI_In/SI_Out","HDR/LD",
                  "SI_Out/SI_Out","LD/SI_Out","LI/SI_Out","homo_LD",
                  "homo_SI_Out","NULL/NULL")

# R-66S RNP
table_all_genotype_R66SRNP <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R66S-RNP") %>%
  filter(Cell_type %in% cell_type)
  
table_all_genotype_R66SRNP_ <- table_all_genotype_R66SRNP %>%
  group_by(Cell_type, Genotype_group) %>%
  filter(Genotype_group %in% genotypes_more_than_100) %>%
  count()

table_all_genotype_R66SRNP %>%
  filter(Genotype_group %in% genotypes_more_than_100) %>%
  group_by(Cell_type) %>%
  count()

table_all_genotype_R66SRNP_ <- table_all_genotype_R66SRNP_ %>%
  mutate(perc = case_when(Cell_type == "11" ~ n*100/714,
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
  mutate(Order = case_when(Genotype_group == "HBD/SI_In" ~ "A", #HBB+/HBB- 1
                           Genotype_group == "HDR/SCD" ~ "B", #HBB+/HBB-- 1
                           Genotype_group == "HBD/HDR" ~ "C", #HBB+/HBB-- 1
                           Genotype_group == "HDR/SI_In" ~ "D", #HBB+/HBB- 1
                           Genotype_group == "homo_HDR" ~ "E", #HBB+ 1
                           Genotype_group == "homo_HBD" ~ "F", #HBB+ 1
                           Genotype_group == "HBD/SI_Out" ~ "G", #HBB+/HBB-- 1
                           Genotype_group == "HDR/SI_Out" ~ "H", #HBB+ 1
                           Genotype_group == "HDR/LD" ~ "I", #HBB+/HBB-- 1
                           Genotype_group == "SCD/SI_In" ~ "J", #HBB/HBB- 2
                           Genotype_group == "homo_SCD" ~ "K", #HBB 2
                           Genotype_group == "SCD/SI_Out" ~ "L", #HBB/HBB-- 2
                           Genotype_group == "SI_In/SI_In" ~ "M", #HBB-/HBB- 3
                           Genotype_group == "homo_SI_In" ~ "N", #HBB- 3
                           Genotype_group == "LD/SI_In" ~ "O", #HBB-/HBB-- 3
                           Genotype_group == "SI_In/SI_Out" ~ "P", # HBB-/HBB-- 3
                           Genotype_group == "SI_Out/SI_Out" ~ "Q", #HBB--/HBB-- 4
                           Genotype_group == "LD/SI_Out" ~ "R", # HBB--/HBB-- 4
                           Genotype_group == "LI/SI_Out" ~ "S", #HBB--/HBB-- 4
                           Genotype_group == "homo_SI_Out" ~ "T", #HBB-- 4
                           Genotype_group == "homo_LD" ~ "U", #HBB-- 5
                           Genotype_group == "NULL/NULL" ~ "V" #HBB-null 6
)) %>%
  drop_na(Order) %>%
  arrange(Cell_type, Order)

table_all_genotype_R66SRNP_ <- table_all_genotype_R66SRNP_ %>%
  mutate(Group = case_when(Order %in% c("A","B","C","D","E","F","G","H","I") ~ "HBB-corrected",
                            Order %in% c("J","K","L") ~ "HBB-sickle",
                           Order %in% c("M","N","O","P") ~ "HBB-in frame SI",
                           Order %in% c("Q","R","S","T") ~ "HBB-out of frame SI",
                           Order %in% c("U") ~ "HBB-LD/LI",
                           Order %in% c("V") ~ "HBB-null"
                            
  )) 

ggplot(table_all_genotype_R66SRNP_, aes(y = perc, x = Cell_type, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
            stat = "alluvium", lode.guidance = "frontback",alpha = .2,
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

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66-RNP_genotypes.pdf',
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
  mutate(perc = case_when(Cell_type == "11" ~ n*100/443,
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
  mutate(Order = case_when(Genotype_group == "HBD/SI_In" ~ "A", #HBB+/HBB- 1
                           Genotype_group == "HDR/SCD" ~ "B", #HBB+/HBB-- 1
                           Genotype_group == "HBD/HDR" ~ "C", #HBB+/HBB-- 1
                           Genotype_group == "HDR/SI_In" ~ "D", #HBB+/HBB- 1
                           Genotype_group == "homo_HDR" ~ "E", #HBB+ 1
                           Genotype_group == "homo_HBD" ~ "F", #HBB+ 1
                           Genotype_group == "HBD/SI_Out" ~ "G", #HBB+/HBB-- 1
                           Genotype_group == "HDR/SI_Out" ~ "H", #HBB+ 1
                           Genotype_group == "HDR/LD" ~ "I", #HBB+/HBB-- 1
                           Genotype_group == "SCD/SI_In" ~ "J", #HBB/HBB- 2
                           Genotype_group == "homo_SCD" ~ "K", #HBB 2
                           Genotype_group == "SCD/SI_Out" ~ "L", #HBB/HBB-- 2
                           Genotype_group == "SI_In/SI_In" ~ "M", #HBB-/HBB- 3
                           Genotype_group == "homo_SI_In" ~ "N", #HBB- 3
                           Genotype_group == "LD/SI_In" ~ "O", #HBB-/HBB-- 3
                           Genotype_group == "SI_In/SI_Out" ~ "P", # HBB-/HBB-- 3
                           Genotype_group == "SI_Out/SI_Out" ~ "Q", #HBB--/HBB-- 4
                           Genotype_group == "LD/SI_Out" ~ "R", # HBB--/HBB-- 4
                           Genotype_group == "LI/SI_Out" ~ "S", #HBB--/HBB-- 4
                           Genotype_group == "homo_SI_Out" ~ "T", #HBB-- 4
                           Genotype_group == "homo_LD" ~ "U", #HBB-- 5
                           Genotype_group == "NULL/NULL" ~ "V" #HBB-null 6
  )) %>%
  drop_na(Order) %>%
  arrange(Cell_type, Order)

table_all_genotype_R66SRD_ <- table_all_genotype_R66SRD_ %>%
  mutate(Group = case_when(Order %in% c("A","B","C","D","E","F","G","H","I") ~ "HBB-corrected",
                           Order %in% c("J","K","L") ~ "HBB-sickle",
                           Order %in% c("M","N","O","P") ~ "HBB-in frame SI",
                           Order %in% c("Q","R","S","T") ~ "HBB-out of frame SI",
                           Order %in% c("U") ~ "HBB-LD/LI",
                           Order %in% c("V") ~ "HBB-null"
                           
  )) 

ggplot(table_all_genotype_R66SRD_, aes(y = perc, x = Cell_type, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
    stat = "alluvium", lode.guidance = "frontback",alpha = .2,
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

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66S-RD_genotypes.pdf',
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
  mutate(perc = case_when(Cell_type == "11" ~ n*100/498,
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
  mutate(Order = case_when(Genotype_group == "HBD/SI_In" ~ "A", #HBB+/HBB- 1
                           Genotype_group == "HDR/SCD" ~ "B", #HBB+/HBB-- 1
                           Genotype_group == "HBD/HDR" ~ "C", #HBB+/HBB-- 1
                           Genotype_group == "HDR/SI_In" ~ "D", #HBB+/HBB- 1
                           Genotype_group == "homo_HDR" ~ "E", #HBB+ 1
                           Genotype_group == "homo_HBD" ~ "F", #HBB+ 1
                           Genotype_group == "HBD/SI_Out" ~ "G", #HBB+/HBB-- 1
                           Genotype_group == "HDR/SI_Out" ~ "H", #HBB+ 1
                           Genotype_group == "HDR/LD" ~ "I", #HBB+/HBB-- 1
                           Genotype_group == "SCD/SI_In" ~ "J", #HBB/HBB- 2
                           Genotype_group == "homo_SCD" ~ "K", #HBB 2
                           Genotype_group == "SCD/SI_Out" ~ "L", #HBB/HBB-- 2
                           Genotype_group == "SI_In/SI_In" ~ "M", #HBB-/HBB- 3
                           Genotype_group == "homo_SI_In" ~ "N", #HBB- 3
                           Genotype_group == "LD/SI_In" ~ "O", #HBB-/HBB-- 3
                           Genotype_group == "SI_In/SI_Out" ~ "P", # HBB-/HBB-- 3
                           Genotype_group == "SI_Out/SI_Out" ~ "Q", #HBB--/HBB-- 4
                           Genotype_group == "LD/SI_Out" ~ "R", # HBB--/HBB-- 4
                           Genotype_group == "LI/SI_Out" ~ "S", #HBB--/HBB-- 4
                           Genotype_group == "homo_SI_Out" ~ "T", #HBB-- 4
                           Genotype_group == "homo_LD" ~ "U", #HBB-- 5
                           Genotype_group == "NULL/NULL" ~ "V" #HBB-null 6
  )) %>%
  drop_na(Order) %>%
  arrange(Cell_type, Order)

table_all_genotype_R02RNP_ <- table_all_genotype_R02RNP_ %>%
  mutate(Group = case_when(Order %in% c("A","B","C","D","E","F","G","H","I") ~ "HBB-corrected",
                           Order %in% c("J","K","L") ~ "HBB-sickle",
                           Order %in% c("M","N","O","P") ~ "HBB-in frame SI",
                           Order %in% c("Q","R","S","T") ~ "HBB-out of frame SI",
                           Order %in% c("U") ~ "HBB-LD/LI",
                           Order %in% c("V") ~ "HBB-null"
                           
  )) 

ggplot(table_all_genotype_R02RNP_, aes(y = perc, x = Cell_type, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
    stat = "alluvium", lode.guidance = "frontback",alpha = .2,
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

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02-RNP_genotypes.pdf',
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
  mutate(perc = case_when(Cell_type == "11" ~ n*100/349,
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
  mutate(Order = case_when(Genotype_group == "HBD/SI_In" ~ "A", #HBB+/HBB- 1
                           Genotype_group == "HDR/SCD" ~ "B", #HBB+/HBB-- 1
                           Genotype_group == "HBD/HDR" ~ "C", #HBB+/HBB-- 1
                           Genotype_group == "HDR/SI_In" ~ "D", #HBB+/HBB- 1
                           Genotype_group == "homo_HDR" ~ "E", #HBB+ 1
                           Genotype_group == "homo_HBD" ~ "F", #HBB+ 1
                           Genotype_group == "HBD/SI_Out" ~ "G", #HBB+/HBB-- 1
                           Genotype_group == "HDR/SI_Out" ~ "H", #HBB+ 1
                           Genotype_group == "HDR/LD" ~ "I", #HBB+/HBB-- 1
                           Genotype_group == "SCD/SI_In" ~ "J", #HBB/HBB- 2
                           Genotype_group == "homo_SCD" ~ "K", #HBB 2
                           Genotype_group == "SCD/SI_Out" ~ "L", #HBB/HBB-- 2
                           Genotype_group == "SI_In/SI_In" ~ "M", #HBB-/HBB- 3
                           Genotype_group == "homo_SI_In" ~ "N", #HBB- 3
                           Genotype_group == "LD/SI_In" ~ "O", #HBB-/HBB-- 3
                           Genotype_group == "SI_In/SI_Out" ~ "P", # HBB-/HBB-- 3
                           Genotype_group == "SI_Out/SI_Out" ~ "Q", #HBB--/HBB-- 4
                           Genotype_group == "LD/SI_Out" ~ "R", # HBB--/HBB-- 4
                           Genotype_group == "LI/SI_Out" ~ "S", #HBB--/HBB-- 4
                           Genotype_group == "homo_SI_Out" ~ "T", #HBB-- 4
                           Genotype_group == "homo_LD" ~ "U", #HBB-- 5
                           Genotype_group == "NULL/NULL" ~ "V" #HBB-null 6
  )) %>%
  drop_na(Order) %>%
  arrange(Cell_type, Order)

table_all_genotype_R02RD_ <- table_all_genotype_R02RD_ %>%
  mutate(Group = case_when(Order %in% c("A","B","C","D","E","F","G","H","I") ~ "HBB-corrected",
                           Order %in% c("J","K","L") ~ "HBB-sickle",
                           Order %in% c("M","N","O","P") ~ "HBB-in frame SI",
                           Order %in% c("Q","R","S","T") ~ "HBB-out of frame SI",
                           Order %in% c("U") ~ "HBB-LD/LI",
                           Order %in% c("V") ~ "HBB-null"
                           
  )) 

ggplot(table_all_genotype_R02RD_, aes(y = perc, x = Cell_type, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
    stat = "alluvium", lode.guidance = "frontback",alpha = .2,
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

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02-RD_genotypes.pdf',
       dpi = 300,
       device = 'pdf',
       width = 8,
       height = 8,
       units = 'in')

################## Genotype diversity ###############
# R-66S RNP
table_genotype_div_R66SRNP <- table_all_genotype %>%
  filter(treatment != "UT") %>%
  filter(treatment == "R66S-RNP") %>%
  filter(Cell_type %in% cell_type)

table_genotype_div_R66SRNP_ <- table_genotype_div_R66SRNP %>%
  group_by(Day, Genotype) %>%
  count () %>%
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-corrected",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-corrected",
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
  filter(Genotype != "NULL/NULL") %>%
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
  mutate(Order = case_when(Group == "HBB-corrected" ~ "A", 
                           Group == "HBB-sickle" ~ "B", 
                           Group == "HBB-in frame SI" ~ "C", 
                           Group == "HBB-out of frame SI" ~ "D", 
                           Group == "HBB-LD/LI" ~ "E",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R66SRNP_, aes(y = perc, x = Day, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
    stat = "alluvium", lode.guidance = "frontback",alpha = .2,
    color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5) +
  scale_fill_manual(values = c("#91D1C2","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66S-RNP_genotypes_div.pdf',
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
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-corrected",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-corrected",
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
  filter(Genotype != "NULL/NULL") %>%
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
  mutate(Order = case_when(Group == "HBB-corrected" ~ "A", 
                           Group == "HBB-sickle" ~ "B", 
                           Group == "HBB-in frame SI" ~ "C", 
                           Group == "HBB-out of frame SI" ~ "D", 
                           Group == "HBB-LD/LI" ~ "E",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R66SRD_, aes(y = perc, x = Day, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
    stat = "alluvium", lode.guidance = "frontback",alpha = .2,
    color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5) +
  scale_fill_manual(values = c("#91D1C2","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R66S-RD_genotypes_div.pdf',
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
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-corrected",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-corrected",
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
  filter(Genotype != "NULL/NULL") %>%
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
  mutate(Order = case_when(Group == "HBB-corrected" ~ "A", 
                           Group == "HBB-sickle" ~ "B", 
                           Group == "HBB-in frame SI" ~ "C", 
                           Group == "HBB-out of frame SI" ~ "D", 
                           Group == "HBB-LD/LI" ~ "E",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R02RNP_, aes(y = perc, x = Day, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
    stat = "alluvium", lode.guidance = "frontback",alpha = .2,
    color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5) +
  scale_fill_manual(values = c("#91D1C2","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02-RNP_genotypes_div.pdf',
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
  mutate(Group = case_when(grepl("HDR", Genotype,  ignore.case = TRUE) ~ "HBB-corrected",
                           grepl("HBD", Genotype, ignore.case = TRUE) ~ "HBB-corrected",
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
  filter(Genotype != "NULL/NULL") %>%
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
  mutate(Order = case_when(Group == "HBB-corrected" ~ "A", 
                           Group == "HBB-sickle" ~ "B", 
                           Group == "HBB-in frame SI" ~ "C", 
                           Group == "HBB-out of frame SI" ~ "D", 
                           Group == "HBB-LD/LI" ~ "E",
  )) %>%
  arrange(Day, Order)

ggplot(table_genotype_div_R02RD_, aes(y = perc, x = Day, fill = Group, alluvium = Order, stratum = Order) )+
  geom_flow(
    stat = "alluvium", lode.guidance = "frontback",alpha = .2,
    color = 'black',width = 1/6) +
  geom_stratum(width = 0.5, alpha = 1) +
  geom_text(stat = "stratum", aes(label = n, fontface = "bold"),size = 5) +
  scale_fill_manual(values = c("#91D1C2","#F39B7F","#E64B35","#3C5488","#00A087")) +
  scale_y_continuous(NULL, expand = c(0,0)) +
  cowplot::theme_minimal_hgrid() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1,face ="bold", color = "black"),
        axis.text.y = element_text(face ="bold", color = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", size=1))

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Genotypes/R02-RD_genotypes_div.pdf',
       dpi = 300,
       device = 'pdf',
       width = 6,
       height = 8,
       units = 'in')

############ FUNCTIONS ##############
nmean <- function(x) {
  -1*mean(x) 
}

fun_mean <- function(x){
  return(data.frame(y=mean(x),label=mean(x,na.rm=T)))}

show_col(pal_d3()(10))
pal_d3()
pal_locuszoom()

