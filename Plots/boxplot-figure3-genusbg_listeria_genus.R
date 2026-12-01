setwd("/Users/srinithipurushothaman/Desktop/02092026/030926/Figure3/adaptive-LM/")

library(dplyr)
library(ggplot2)
library(patchwork)

options(scipen=9999)

dat_swab_0h=read.csv("Background/Genus-bg-with-listeria-complete.txt",sep = "\t",header = T)
dat_swab_0h$Swab.Type=factor(dat_swab_0h$Swab.Type, levels = c("sponge", "cotton", "nylon"))
dat_swab_0h$mode=factor(dat_swab_0h$mode, levels = c("n", "a"))
dat_swab_0h$Treatment=factor(dat_swab_0h$Treatment,levels = c("L6","L4","L2"))

df_normal=dat_swab_0h %>% filter(mode == "n")

lis_genus=read.csv("Listeria-genus.txt",sep = "\t",header = T)
lis_genus$Swab.Type=factor(lis_genus$Swab.Type, levels = c("sponge", "cotton", "nylon"))
lis_genus$mode=factor(lis_genus$mode, levels = c("n", "a"))

genus_colors <- c(
  "Bacillus"       = "#F4A6C6", "Enterococcus"   = "#8FD175",
  "Escherichia"    = "#1B9E77", "Listeria"       = "#8E2043",
  "Proteus"        = "#7C7CD6", "Pseudomonas"    = "#E5348E",
  "Rhodococcus"    = "#E8B800", "Staphylococcus" = "#4169E1",
  "Yersinia"       = "#6E6E6E"
)


bg_reads=ggplot(df_normal)+
  aes(x=Swab.Type,y=total_mapped_bases/1000000,fill=genus)+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
             color = "black", size = 1.2, show.legend = FALSE)+
  scale_fill_manual(values=genus_colors)+
  theme_classic()+
  theme(text = element_text(family = "Helvetica",colour = "black",size = 12))+
  theme(axis.text.x = element_text(family = "Helvetica",colour = "black",size = 12))+
  theme(axis.text.y = element_text(family = "Helvetica",colour = "black",size = 12))+
  theme(axis.title.y = element_text(margin = margin(r = 12)))+
  theme(legend.text = element_text(face = "italic",family = "Helvetica",colour = "black",size = 12))+
  labs(x="",y="Background genus (Mbases)",fill="Genus")


bg_rel_reads=ggplot(df_normal)+
  aes(x=Swab.Type,y=relative_abundance_reads,fill=genus)+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
             color = "black", size = 1.2, show.legend = FALSE)+
  scale_fill_manual(values=genus_colors)+
  theme_classic()+
  theme(text = element_text(family = "Helvetica",colour = "black",size = 12))+
  theme(axis.text.x = element_text(family = "Helvetica",colour = "black",size = 12))+
  theme(axis.text.y = element_text(family = "Helvetica",colour = "black",size = 12))+
  theme(axis.title.y = element_text(margin = margin(r = 12)))+
  theme(legend.text = element_text(face = "italic",family = "Helvetica",colour = "black",size = 12))+
  labs(x="",y="Relative abundace (% reads)",fill="Genus")

bg_rel_reads


genus_bg=ggplot(df_normal)+
  aes(x=Swab.Type,y=total_mapped_bases/1000000)+
  geom_jitter(aes(colour = genus),
              position = position_jitter(width = 0.15, height = 0, seed = 1),
              size = 3, alpha = 0.9)+
  scale_colour_manual(values = genus_colors, breaks = names(genus_colors), name = "Genus")+
  theme_classic() +
  theme(text = element_text(family = "Helvetica", colour = "black", size = 12),
        axis.text.x = element_text(family = "Helvetica", colour = "black", size = 12),
        axis.text.y = element_text(family = "Helvetica", colour = "black", size = 12),
        axis.title.y = element_text(margin = margin(r = 12)),
        axis.title.y.left = element_text(family = "Helvetica", colour = "black", size = 12),
        panel.grid = element_blank(),
        legend.text = element_text(face = "italic", family = "Helvetica", colour = "black", size = 12)) +
  scale_y_log10() +
  labs(x = "swabbing material", y = "Background genus (Mbases) log10", fill = "")

genus_bg <- ggplot(df_normal, aes(x = Swab.Type, y = total_mapped_bases/1000000)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "black") +
  geom_jitter(aes(colour = genus),
              position = position_jitter(width = 0.15, height = 0, seed = 1),
              size = 3, alpha = 0.9) +
  scale_colour_manual(values = genus_colors, breaks = names(genus_colors), name = "Genus") +
  theme_classic() +
  theme(text = element_text(family = "Helvetica", colour = "black", size = 12),
        axis.text.x = element_text(family = "Helvetica", colour = "black", size = 12),
        axis.text.y = element_text(family = "Helvetica", colour = "black", size = 12),
        axis.title.y = element_text(margin = margin(r = 12)),
        axis.title.y.left = element_text(family = "Helvetica", colour = "black", size = 12),
        panel.grid = element_blank(),
        legend.text = element_text(face = "italic", family = "Helvetica", colour = "black", size = 12)) +
  scale_y_log10() +
  labs(x = "swabbing material", y = "Background genus (Mbases) log10", fill = "")


listeria_genus=ggplot(lis_genus)+
  aes(x=Swab.Type,y=total_mapped_bases/1000000,fill = mode)+
  geom_boxplot(outlier.shape = NA)+
  scale_fill_manual(values=c("#8E2043","#F0C8D6"), labels=c("n","a"))+
  #scale_fill_manual(values=c("purple","#B4A2E2"), labels=c("n","a"))+
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2), show.legend = FALSE)+
  theme_classic()+
  theme(text = element_text(family = "Helvetica",colour = "black",size = 12),
        axis.text.x = element_text(family = "Helvetica",colour = "black",size = 12),
        axis.text.y = element_text(family = "Helvetica",colour = "black",size = 12),
        axis.title.y = element_text(margin = margin(r = 12)),
        axis.title.y.left = element_text(family = "Helvetica",colour = "black",size = 12),
        panel.grid = element_blank())+
  scale_y_log10()+
  labs(x="",y="Listeria (Mbases) log10",fill="")

listeria_rel_bases=ggplot(lis_genus)+
  aes(x=Swab.Type,y=relative_abundance_bases,fill = mode)+
  geom_boxplot(outlier.shape = NA)+
  scale_fill_manual(values=c("#8E2043","#F0C8D6"), labels=c("n","a"))+
  #scale_fill_manual(values=c("purple","#B4A2E2"), labels=c("n","a"))+
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2), show.legend = FALSE)+
  theme_classic()+
  theme(text = element_text(family = "Helvetica",colour = "black",size = 12),
        axis.text.x = element_text(family = "Helvetica",colour = "black",size = 12),
        axis.text.y = element_text(family = "Helvetica",colour = "black",size = 12),
        axis.title.y = element_text(margin = margin(r = 12)),
        axis.title.y.left = element_text(family = "Helvetica",colour = "black",size = 12),
        panel.grid = element_blank())+
  scale_y_log10()+
  labs(x="",y="Listeria (% bases) log10",fill="")

listeria_rel_bases
sum(lis_genus$relative_abundance_bases <= 0, na.rm = TRUE)


fig=listeria_genus/bg_reads+plot_annotation(tag_levels = "A")
fig2=listeria_rel_bases/bg_rel_reads

fig2

ggsave("Figure3ab-140926-relative.pdf", width = 10, height = 8, units = "in")
