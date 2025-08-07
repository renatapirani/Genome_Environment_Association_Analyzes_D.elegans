#### Manhatan Plot ####
### script med by Renata Pirani and Lily Pecy


#install.packages("ggrepel")
library(ggrepel)
library(tidyverse)

setwd("~/Documents/UCLA/Project/D.elegans_GEA/scripts/Manhatan_plot/")

names <- read_delim("Chrom_names.csv", delim = ",")

# Save as CSV
#write.csv(AllFreq, "AllFreq.csv", row.names = T)
#write.csv(outliers_RDA_swiss, "outliers_RDA_swiss.csv", row.names = T)

#Load data
AllFreq <- read.csv("AllFreq.csv")
outliers_RDA <- read.csv("cand_snp_lfmm_rda.csv")

Outliers <- rep("Neutral", length(colnames(AllFreq)))

#Outliers[colnames(AllFreq)%in%outliers_RDA_swiss$Loci] <- "All outliers"
Outliers[colnames(AllFreq)%in%cand_snp_lfmm_rda$Loci] <- "All outliers"
#Outliers[colnames(AllFreq)%in%outliers_RDA_swiss$Loci] <- "Top outliers"

Outliers <- factor(Outliers, levels = c("Neutral", "All outliers"))
TAB_manhatan <- data.frame(pos = colnames(AllFreq),
                           pvalues = rdadapt_env$p.values, 
                           Outliers = Outliers)
TAB_manhatan <- TAB_manhatan[order(TAB_manhatan$Outliers),]
TAB_manhatan <- TAB_manhatan %>% as_tibble()
TAB_manhatan <- TAB_manhatan %>%
  separate_wider_delim(pos, names = c("Chr1","Chr2","pos"), delim = "_") %>%
  tidyr::unite(Chr1:Chr2, col = "Chr", sep = "_") %>%
  left_join(names, by ="Chr") %>%
  mutate(pos = as.numeric(pos)) %>%
  drop_na() %>%
  arrange(Chr.new,pos)

write_delim(TAB_manhatan, delim = "/t", "TAB_manhatan_temp.tsv")
TAB_manhatan_temp <- read_tsv("TAB_manhatan_temp2.tsv") # we did the positions on excel
chr.length <- read_csv("Chr.lengths.csv")

chrom.l <- TAB_manhatan_temp %>%
  group_by(Chr.new) %>%
  summarise(length = max(Chr.cum_pos)) %>%
  drop_na()
## colour chromosomes
odd <- seq(1,15,2)
even <- seq(2,15,2)
TAB_manhatan_temp$color <- NA
TAB_manhatan_temp$color[TAB_manhatan_temp$Chr.new %in% odd] <- "grey"
TAB_manhatan_temp$color[TAB_manhatan_temp$Chr.new %in% even] <- "grey40"
outliers <- TAB_manhatan_temp %>%
  drop_na(Genes)


TAB_manhatan_temp %>%
  ggplot(aes(x = Chr.cum_pos, y = -log10(pvalues))) +
  geom_point(pch = 16, alpha = 1, col = TAB_manhatan_temp$color) +
  geom_point(data = outliers, 
             shape = 21, 
             colour = "darkorange",
             fill = "darkorange",
             pch = 16, alpha = 1) +
  theme_bw() +
  #geom_vline(xintercept = chrom.l$length, col = "grey50") +
  scale_x_continuous(breaks = chr.length$Pos.cum,
                     labels = chr.length$Chr.new) +
  xlab("Chromosome") + ylab("-log10(p.values)") +
  #geom_hline(yintercept=-log10(thres_env), linetype="dashed", color = gray(.80), size=0.6) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color = gray(.80), size=0.6) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  geom_label_repel(data = TAB_manhatan_temp, aes(label = Genes))
  


pdf("plot_Manhatan_final.pdf")
ManhatanPlot_RDA
dev.off()




