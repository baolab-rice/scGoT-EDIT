library(ggplot2)

data <- read.csv("/Users/mingmingcao/Desktop/scRNAseq/scHBB/20221005_Violin_plot/violin_plot_20221005_from_test50_InOut.csv")
head(data)

data_filtered <- subset(data, Genotype == "homo_HDR" | "homo_SCD" | "homo_SI_In"|"homo_SI_Out"|"HDR/SI_Out"|"SI_Out/SI_Out"|"SCD/SI_Out"|"HDR/SCD")

data_filtered$β.Like.globins.α.globin <- scale(data_filtered$β.Like.globins.α.globin)
data_filtered$β.globin.α.globin <- scale(data_filtered$β.globin.α.globin)
data_filtered$γ.globin.α.globin <- scale(dat_filtereda$γ.globin.α.globin)

theme_style <-theme(
  axis.text.x = element_text(
    angle = 45,
    vjust = 1,
    hjust = 1),
  panel.background = element_rect(fill = "white", colour = NA),
  # no background and no grid
  panel.border     = element_blank(),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  
  # show axes
  axis.line      = element_line(colour = "black", size = rel(1)),
  
  # match legend key to panel.background
  legend.key       = element_blank(),
  legend.position = "none",
  
  # simple, black and white strips
  strip.background = element_rect(fill = "white", colour = "black", size = rel(2)),
  # NB: size is 1 but clipped, it looks like the 0.5 of the axes
  
  complete = TRUE
) 

p1 <- ggplot(data, aes(x=factor(Genotype, level=c('InFrame/InFrame', 'InFrame/OutFrame', 'OutFrame/OutFrame','NULL/NULL')), y=β.Like.globins.α.globin,fill=Genotype)) +
  geom_violin(trim = FALSE) +
  geom_jitter(shape=16, size=0.5 ,position=position_jitter(0.2),color = "black") +
  theme_style

p2 <- ggplot(data, aes(x=factor(Genotype, level=c('InFrame/InFrame', 'InFrame/OutFrame', 'OutFrame/OutFrame','NULL/NULL')), y=β.globin.α.globin,fill=Genotype)) +
  geom_violin(trim = FALSE) +
  geom_jitter(shape=16, size=0.5 ,position=position_jitter(0.2),color = "black") +
  theme_style

p3 <- ggplot(data, aes(x=factor(Genotype, level=c('InFrame/InFrame', 'InFrame/OutFrame', 'OutFrame/OutFrame','NULL/NULL')), y=γ.globin.α.globin,fill=Genotype)) +
  geom_violin(trim = FALSE) +
  geom_jitter(shape=16, size=0.5 ,position=position_jitter(0.2),color = "black") +
  theme_style

p1
p2
p3

### Stats comparison
library(tidyverse)
library(rstatix)
library(ggpubr)

vec <- c("NULL/NULL")
data2 <- data[! data$Genotype %in% vec, ]

data2 %>%
  group_by(Genotype) 
  
res1.aov <- data2 %>% anova_test(β.Like.globins.α.globin ~ Genotype)
res2.aov <- data2 %>% anova_test(β.globin.α.globin ~ Genotype)
res3.aov <- data2 %>% anova_test(γ.globin.α.globin ~ Genotype)
res1.aov
res2.aov
res3.aov

pwc1 <- data2 %>%
  pairwise_t_test(β.Like.globins.α.globin ~ Genotype, p.adjust.method = "bonferroni")
pwc2 <- data2 %>%
  pairwise_t_test(β.globin.α.globin ~ Genotype, p.adjust.method = "bonferroni")
pwc3 <- data2 %>%
  pairwise_t_test(γ.globin.α.globin ~ Genotype, p.adjust.method = "bonferroni")
pwc1
pwc2
pwc3




