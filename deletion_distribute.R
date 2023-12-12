# install.packages("tidyverse")
library(tidyverse)

deletions <- read.csv("/Users/mingmingcao/Desktop/LongAmpSeq/Manuscript/FS17.csv")

plot <- stripchart(Length ~ Cluster_size, 
                   data = deletions,pch = 16, 
                   frame = FALSE, 
                   vertical = TRUE,
                   method = "jitter")

plot +
  geom_point() 