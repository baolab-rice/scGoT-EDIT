library(dplyr)
library(tidyr)
library(ggplot2)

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