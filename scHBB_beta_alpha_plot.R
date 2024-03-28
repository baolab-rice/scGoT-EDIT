library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpmisc)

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
  mutate("Normalized_beta" = log((HBB+HBD+HBG)/nCount_RNA*10000+1))

cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11")
comparisons = list(c("HBB", "alpha"),c("HBB_HBD", "alpha"), c("HBB_HBG", "alpha"),c("beta", "alpha"))
genotype_groups = c("homo_SCD","homo_SI_In","homo_HDR",
                   "SI_In/SI_Out","homo_SI_Out","NULL/NULL","SI_Out/SI_Out",
                   "HDR/SI_Out","HDR/SCD", "SI_In/SI_In","HDR/SI_In","SCD/SI_Out",
                    "SCD/SI_In","multi","LD/SI_Out","LD/LD","homo_HBD",
                    "LD/SI_In","HBD/SI_In","HBD/SI_Out","LD/LD")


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
      
      ggplot(table_subset, aes(x=treatment, y=beta/alpha, color=treatment)) + 
        geom_violin() +
        geom_jitter(height = 0, width = 0.25, size = 0.3) +
        theme_bw() +
        theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) + 
        ylim(0,10) + 
        facet_wrap(~factor(Genotype_group, c("homo_HDR","homo_HBD","homo_SCD","HDR/SCD","homo_SI_In","HDR/SI_In",
                                             "HBD/SI_In","SCD/SI_In","SI_In/SI_In","HDR/SI_Out","HBD/SI_Out","SCD/SI_Out",
                                             "SI_Out/SI_Out","LD/SI_Out","LD/LD","homo_SI_Out","LD/LD","NULL/NULL"
                                             "SI_In/SI_Out","LD/SI_In","LD/SI_Out")), 
                   nrow = 6)
      
      #facet_wrap(~factor(Genotype_group, c("homo_HDR","homo_HBD","homo_SCD","HDR/SCD",
       #                                    "homo_SI_In","HDR/SI_In","HBD/SI_In","SCD/SI_In",
        #                                   "SI_In/SI_In","HDR/SI_Out","HBD/SI_Out","SCD/SI_Out",
         #                                  "homo_SI_Out","SI_Out/SI_Out","SI_In/SI_Out","multi",
          #                                 "LD/LD","LD/SI_In","LD/SI_Out","NULL/NULL"))
                 
      filename <- paste("scHBB_3rd_",i,"_beta_vs_alpha_violinplot_20240315.png",sep='')
      
      ggsave(file = filename,
             path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
             dpi = 300,
             device = 'png',
             width = 3200,
             height = 2400,
             units = 'px')
}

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
genotype_groups = c("SI_Out/SI_Out","LD/SI_Out","homo_LD","homo_SI_Out","LD/LD","NULL/NULL")
cell_type = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11")
abs <- c(-115, 0.318, -85.7, 0.335, 48.6, 0.284, 201, 0.235, -32.8, 0.316, 134, 0.249, 438, 0.193, 165, 0.223)
# genotype group less 500 cells were removed
# vs alpha
j = 1
for (i in cell_type){
  table_subset <- subset(table_3rd, subset = Cell_type == i)
  table_subset <- subset(table_subset, Genotype_group %in% genotype_groups)
  
  ggplot(table_subset, aes(x=HBB, y=alpha)) + 
    geom_point(size = 1, shape = 1,color = "#555555") +
    geom_smooth(method = lm,color = "#555555") + 
    #geom_abline(intercept = abs[j], slope = abs[j+1], color = "#bcf60c", linewidth = 1 ) +
    xlim(0,6000) + 
    ylim(0,2000) + 
    ggtitle(i) +
    facet_wrap(~factor(Genotype_group, c("SI_Out/SI_Out","LD/SI_Out","homo_LD","homo_SI_Out","LD/LD","NULL/NULL")), 
               ncol = 6)
  
  filename <- paste("scHBB_3rd_",i,"_HBB_vs_alpha_20240326.png",sep='')
  
  ggsave(file = filename,
         path = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/HBBs/betavsalpha',
         dpi = 300,
         device = 'png',
         width = 4800,
         height = 600,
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

## Stats 
table_3rd_ori <- table_3rd
table_3rd <- subset(table_3rd, Cell_type %in% c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11"))
table_3rd$Cell_type <- factor(table_3rd$Cell_type, levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11"))

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-1_119:120"), aes(x = Cell_type, y = Normalized_HBG, color = Cell_type, fill = Cell_type)) + 
  geom_violin(color="#555555") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "#555555") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5)

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-1_2.png',
       dpi = 300,
       device = 'png',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-8_117:125"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="#555555") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "#555555") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5)

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-8_2.png',
       dpi = 300,
       device = 'png',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-26_114:140"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="#555555") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "#555555") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5)

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-26_2.png',
       dpi = 300,
       device = 'png',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-2_116:118"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="#555555") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "#555555") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5)

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-2_2.png',
       dpi = 300,
       device = 'png',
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

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-13.png',
       dpi = 300,
       device = 'png',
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

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R66S-16.png',
       dpi = 300,
       device = 'png',
       width = 2400,
       height = 1200,
       units = 'px')

#
Colors <- c("#F45E5A","#C18504", "#6BA205", "#17B555", "#18B3B7", "#1395FF", "#B85EFF", "#FC41C1")
Colors2 <- c("#F45E5A","#C18504", "#6BA205", "#17B555", "#18B3B7", "#1395FF","#FC41C1")

ggplot(subset(table_3rd, Genotype == "homo_SI_In-9_127:136"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="#555555") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "#555555") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5)

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R02-9_2.png',
       dpi = 300,
       device = 'png',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out-8_129:137"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="#555555") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "#555555") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5)

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R02-8_2.png',
       dpi = 300,
       device = 'png',
       width = 2400,
       height = 1200,
       units = 'px')
Colors <- c("#F45E5A","#C18504", "#6BA205", "#17B555", "#18B3B7", "#1395FF", "#FC41C1")
subset_SI <- subset(table_3rd, (Genotype == "homo_SI_Out+1_135:136")) 
subset_SI <- subset(subset_SI, Cell_type != "Late-OrthoE")
subset_SI$Cell_type <- factor(subset_SI$Cell_type, levels = c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "11"))


ggplot(subset_SI, aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="#555555") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "#555555") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5) +
  scale_fill_manual(values = Colors) + 
  scale_color_manual(values = Colors)

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R02+1_2_2.png',
       dpi = 300,
       device = 'png',
       width = 2400,
       height = 1200,
       units = 'px')

ggplot(subset(table_3rd, Genotype == "homo_SI_Out+2_136:138"), aes(x = Cell_type, y = Normalized_HBG, color=Cell_type, fill = Cell_type)) + 
  geom_violin(color="#555555") + 
  geom_jitter(height = 0, width = 0.25, size = 0.3,color = "#555555") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  ylim(0,8.5)

ggsave(file = '/Users/mingmingcao/Desktop/scRNAseq/scHBB/scHBB/3rd/GoT/Figures/Specifc_SI/R02+2_2.png',
       dpi = 300,
       device = 'png',
       width = 2400,
       height = 1200,
       units = 'px')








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




## In late-orthoEs 
#### HBG low
table_3rd <- subset(table_3rd, Cell_type %in% c("ProE", "BasoE", "Early-PolyE", "Late-PolyE", "Early-OrthoE", "Mid-OrthoE", "Late-OrthoE", "11"))
data_subset <- subset(table_3rd, subset = seurat_clusters == "12")

data_subset$Genotype_group = with(data_subset, reorder(Genotype_group, Normalized_HBB, nmedian))
color_HBG_low <- c("#FED0A2",
                   "#0B5001",
                   "#BBF60C",
                   "#FED0A2",
                   "#0B5001",
                   "#BBF60C",
                   "#FED0A2",
                   "#0B5001",
                   "#3348CF",
                   "#0B5001",
                   "#FED0A2",
                   "#3348CF",
                   "#3348CF",
                   "#BBF60C")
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
       aes(x = Genotype_group, y = Normalized_beta, fill = Genotype_group)) + 
  geom_boxplot(color = "#333333",outlier.colour = "#555555",notchwidth = 1) + 
  scale_fill_manual(values=color_HBG_low) +
  #scale_color_manual(values="#555555") +
  ylim(8,9) +
  geom_jitter(height = 0, width = 0.25, size = 0.3, color = "#555555") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5, color = "#555555") + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))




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
color_HBG_high <- c("#BBF60C",
                    "#FED0A2",
                    "#FED0A2",
                    "#0B5001",
                    "#FED0A2",
                    "#0B5001",
                    "#BBF60C",
                    "#3348CF",
                    "#BBF60C",
                    "#3348CF",
                    "#3348CF",
                    "#FED0A2",
                    "#3348CF",
                    "#3348CF",
                    "#909090"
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
  geom_boxplot(color = "#333333",outlier.colour = "#555555",notchwidth = 1) + 
  scale_fill_manual(values=color_HBG_high) +
  ylim(8,9) +
  #geom_jitter(height = 0, width = 0.25, size = 0.3, color = "black") +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5, color = "#555555") + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))


data_subset$Genotype = with(data_subset, reorder(Genotype, beta, median))

ggplot(data_subset, 
       aes(x = Genotype, y = beta, color=Genotype)) + 
  geom_violin() + 
  geom_jitter(height = 0, width = 0.25, size = 0.3) +
  stat_summary(fun.y = median, fun.ymin = median, fun.ymax = median,
               geom = "crossbar", width = 0.5) + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))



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

############ FUNCTIONS ##############
nmean <- function(x) {
  -1*mean(x) 
}

