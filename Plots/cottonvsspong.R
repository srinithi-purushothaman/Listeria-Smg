setwd("/Users/srinithipurushothaman/Desktop/02092026/030926/Cotton_140926/")

library(dplyr)
library(ggplot2)
library(patchwork)

options(scipen=9999)

dat_bg=read.csv("Cotton-140926.txt",sep = "\t",header = T)
dat_bg$Treatment=factor(dat_bg$Treatment,levels = c("L6","L4","L2"))



lis_species= read.csv("Listeria/Listeria-species.txt",sep = "\t",header = T)
lis_species$Treatment=factor(lis_species$Treatment,levels = c("L6","L4","L2"))
                                                           

spec <- lis_species %>% filter(ST %in% c("Listeria monocytogenes","Listeria innocua",
                                         "Listeria ivanovii","Listeria welshimeri"))

spec$ST <- factor(spec$ST, levels = c("Listeria monocytogenes","Listeria innocua",
                                      "Listeria ivanovii","Listeria welshimeri"))

lis_species_st= lis_species%>% filter(ST %in% c("Listeria monocytogenes",
                                                  "ST1" ,"ST35","ST70",
                                                  "ST121"))
lis_species_st$ST <- factor(lis_species_st$ST, levels = c("Listeria monocytogenes",
                                                          "ST1","ST35","ST70","ST121"))

st_colors <- c(
  "Listeria monocytogenes" = "purple",
  "ST1"                    = "#22AFFB",  # dark blue
  "ST35"                   = "powderblue",  # medium-dark blue
  "ST70"                   = "black",  # medium-light blue (was too close to ST35's old color)
  "ST121"                  = "#3A53F0")  # light blue
  
spe_colors <- c(  
  "Listeria innocua"       = "#E97406",
  "Listeria ivanovii"      = "#457005",
  "Listeria welshimeri"    = "turquoise",
  "Listeria monocytogenes" = "purple"
)


genus_colors <- c(
  "Bacillus"       = "#F4A6C6", "Enterococcus"   = "#8FD175",
  "Escherichia"    = "#1B9E77", "Listeria"       = "#8E2043",
  "Proteus"        = "#7C7CD6", "Pseudomonas"    = "#E5348E",
  "Rhodococcus"    = "#E8B800", "Staphylococcus" = "#4169E1",
  "Yersinia"       = "#6E6E6E"
)

bg_reads= ggplot(dat_bg) +
  aes(x = Timepoint, y =relative_abundance_reads , color = genus,shape=relative_abundance_reads>0) +
  geom_point(position = position_jitterdodge(jitter.width = 0.5, dodge.width = 1),
             size = 3, show.legend = TRUE) +
  scale_color_manual(values = genus_colors) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  guides(color = guide_legend(override.aes = list(shape = 16))) +
  facet_wrap(~ Treatment, nrow = 1) +
  theme_classic() +
  theme(text = element_text(family = "Helvetica", colour = "black", size = 12),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(colour = "black", size = 12),
        axis.title.y = element_text(margin = margin(r = 12)),
        legend.text = element_text(face = "italic", colour = "black", size = 12),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey", color = NA)) +
  labs(x = "cotton", y = "Relative abundance (% reads)", color = "Genus")

bg_reads
ggsave("cotton_bg_genus.pdf", width = 8, height = 5, units = "in")

species=ggplot(spec)+
  aes(x=Timepoint,y=relative_abundance_reads,colour=ST,shape=relative_abundance_reads>0)+
  #geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
             size = 3, show.legend = TRUE)+
  scale_color_manual(values=spe_colors)+
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  guides(color = guide_legend(override.aes = list(shape = 16))) +
  facet_wrap(~ Treatment, nrow = 1)+
  #scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.1, base = 10),
                     #breaks = c(0, 1))+
  scale_y_log10()+
  theme_classic() +
  theme(text = element_text(family = "Helvetica", colour = "black", size = 12),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(colour = "black", size = 12),
        axis.title.y = element_text(margin = margin(r = 12)),
        legend.text = element_text(face = "italic", colour = "black", size = 12),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey", color = NA))+
  labs(x = "cotton", y = "Relative abundance (% reads) log10", color = "Species")
species
ggsave("cotton_bg_species.pdf", width = 8, height = 5, units = "in")

sp_st=ggplot(lis_species_st)+
  aes(x=Swab.Type,y=relative_abundance_reads,color=ST,shape=relative_abundance_reads>0)+
  #geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
             size = 3, show.legend = TRUE)+
  scale_color_manual(values=st_colors)+
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  guides(color = guide_legend(override.aes = list(shape = 16))) +
  facet_wrap(~ Treatment, nrow = 1)+
  scale_y_log10()+
  theme_classic() +
  theme(text = element_text(family = "Helvetica", colour = "black", size = 12),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(colour = "black", size = 12),
        axis.title.y = element_text(margin = margin(r = 12)),
        legend.text = element_text(face = "italic", colour = "black", size = 12),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey", color = NA))+
  labs(x="cotton",y="Relative abundance (% reads) log10",color="ST")
sp_st

fig=sp_st+species+bg_reads+plot_annotation(tag_levels = "A")
fig
ggsave("cotton_fig4_shaped_revised.pdf", width = 22, height = 5, units = "in")
