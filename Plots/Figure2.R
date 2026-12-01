# ============================================================================
# Four-panel relative abundance figure
#
#   Panel A: Listeria monocytogenes + STs        -- log10 scale
#            denominator = total GENUS-level reads
#   Panel B: Listeria species (monocytogenes, innocua, ivanovii, welshimeri)
#            -- log10 scale
#            denominator = total GENUS-level reads
#   Panel C: Background genus                    -- linear scale
#
# All panels plot % of READS only.


library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(scales)
library(forcats)
library(patchwork)
library(ggbeeswarm)

setwd("/usr/path/to/input/file")

TIMEPOINT_ORDER <- c("0h", "4h", "12h", "24h", "24h_2")
LEVEL_ORDER     <- c("L6", "L4", "L2")

LM <- "Listeria monocytogenes"

# ----------------------------------------------------------------------------
# Colour palettes -- master list. Panels A/B (ST-level) and Panel C
# (species-level) each use a subset of this master list so that colours
# stay identical across panels (e.g. "Listeria monocytogenes" is purple in
# all three).
# ----------------------------------------------------------------------------
st_colors <- c(
  "Listeria monocytogenes" = "purple",
  "ST1"                    = "#22AFFB",  # dark blue
  "ST35"                   = "powderblue",  # medium-dark blue
  "ST70"                   = "black",  # medium-light blue 
  "ST121"                  = "#3A53F0",  # light blue
  "Listeria innocua"       = "#E97406",
  "Listeria ivanovii"      = "#457005",
  "Listeria welshimeri"    = "turquoise"
)

# Positional labels aligned to st_colors above (ST1/ST35/ST70/ST121 get a
# leading tab-space indent so they read as nested under
# "Listeria monocytogenes" wherever both appear together).
st_labels <- c(
  "Listeria monocytogenes",
  "     ST1",
  "     ST35",
  "     ST70",
  "     ST121",
  "Listeria innocua",
  "Listeria ivanovii",
  "Listeria welshimeri"
)

# Panels A & B subset: Listeria monocytogenes + STs only
st_colors_top <- st_colors[c("Listeria monocytogenes", "ST1", "ST35", "ST70", "ST121")]
st_labels_top <- st_labels[1:5]

# Panel C subset: all four Listeria species (no STs)
st_colors_species <- st_colors[c("Listeria monocytogenes", "Listeria innocua",
                                 "Listeria ivanovii", "Listeria welshimeri")]
st_labels_species <- st_labels[c(1, 6, 7, 8)]

genus_colors <- c(
  "Bacillus"       = "#F4A6C6", "Enterococcus"   = "#8FD175",
  "Escherichia"    = "#1B9E77", "Listeria"       = "#8E2043",
  "Proteus"        = "#7C7CD6", "Pseudomonas"    = "#E5348E",
  "Rhodococcus"    = "#E8B800", "Staphylococcus" = "#4169E1",
  "Yersinia"       = "#6E6E6E"
)

# ----------------------------------------------------------------------------
# Loader -- reads relative_abundance_reads only (bases is not used here),
# 
#
# sample_id and total_reads are carried through: renorm_to_taxon() needs both,
# and the other panels ignore them. any_of() is used so a source file without
# a total_reads column (e.g. Genus_bg.txt) still loads.
# ----------------------------------------------------------------------------
load_reads <- function(path, taxon_col) {
  read_tsv(path, show_col_types = FALSE) %>%
    mutate(sample_id = paste(basename, Timepoint, sep = "_")) %>%
    rename(level = Treatment, taxon = all_of(taxon_col)) %>%
    mutate(timepoint = factor(Timepoint, levels = TIMEPOINT_ORDER),
           level     = factor(level, levels = LEVEL_ORDER),
           pct       = relative_abundance_reads) %>%
    select(sample_id, level, timepoint, taxon, pct, any_of("total_reads"))
}


# ----------------------------------------------------------------------------
# check_subset() -- assert that child taxa never exceed the parent taxon
# within a sample: no single ST above Lm, and no ST SUM above Lm. Run it on
# any ST-level panel before sharing the figure.
# ----------------------------------------------------------------------------
check_subset <- function(df, parent = LM, label = "panel") {
  res <- df %>%
    group_by(sample_id) %>%
    summarise(parent_pct = pct[taxon == parent][1],
              st_sum     = sum(pct[taxon != parent]),
              st_max     = max(pct[taxon != parent]),
              .groups    = "drop")
  
  bad_sum <- filter(res, st_sum > parent_pct + 1e-6)
  bad_any <- filter(res, st_max > parent_pct + 1e-6)
  
  if (nrow(bad_any) || nrow(bad_sum)) {
    warning(label, ": ", nrow(bad_any), " sample(s) with an ST above ", parent,
            "; ", nrow(bad_sum), " with ST sum above ", parent)
    print(distinct(bind_rows(bad_any, bad_sum)))
  } else {
    message(label, ": OK -- every ST <= ", parent, " and ST sum <= ", parent,
            " in all ", nrow(res), " samples")
  }
  invisible(res)
}

# ----------------------------------------------------------------------------
# Load data -- each source file loaded once, then filtered per panel.
# ----------------------------------------------------------------------------
df_genus <- load_reads("Genus_bg.txt", "genus") %>%
  filter(taxon %in% names(genus_colors)) %>%
  mutate(taxon = factor(taxon, levels = names(genus_colors)))

# Denominator = total genus-level reads (feeds Panels A and C; also supplies
# the raw total_reads that Panel B renormalises).
df_lm_denom_genus <- load_reads("Lm-ST-denomintor-genus.txt", "species")

df_panelA <- df_lm_denom_genus %>%
  filter(taxon %in% names(st_colors_top)) %>%
  mutate(taxon = factor(taxon, levels = names(st_colors_top)))


df_panelB <- df_lm_denom_genus %>%
  filter(taxon %in% names(st_colors_species)) %>%
  mutate(taxon = factor(taxon, levels = names(st_colors_species)))

# Sanity checks -- both should report OK before the figure leaves your desk.
check_subset(df_panelA, label = "Panel A (% total genus reads)")


# ----------------------------------------------------------------------------
# Panel A: Listeria monocytogenes + STs, log scale
# denominator = total genus-level reads
# ----------------------------------------------------------------------------
panel_A <- ggplot(df_panelA, aes(x = timepoint, y = pct, color = taxon,shape = pct > 0)) +
  geom_jitter(position = position_jitter(width = 0.15, height = 0, seed = 1),
              size = 3, alpha = 0.9) +
  scale_color_manual(values = st_colors_top, breaks = names(st_colors_top),
                     labels = st_labels_top, name = "ST") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  guides(color = guide_legend(override.aes = list(shape = 16))) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.1, base = 10),
                     breaks = c(0, 1, 10, 100)) +
  facet_wrap(~ level, nrow = 1) +
  labs(x = NULL, y = "Relative abundance (% reads)  log10") +
  theme_classic(base_size = 14) +
  theme(axis.text.x      = element_text(family = "Helvetica", colour = "black", size = 14),
        axis.text.y      = element_text(family = "Helvetica", colour = "black", size = 14),
        axis.title.y     = element_text(margin = margin(r = 12)),
        legend.text      = element_text(face = "italic", family = "Helvetica", colour = "black", size = 14),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey", color = NA))
panel_A
ggsave("panel_A.pdf",panel_A,width = 12, height = 5)


# ----------------------------------------------------------------------------
# Panel B: Listeria species (mono, innocua, ivanovii, welshimeri), log scale.
# Same pseudo_log transform and breaks as Panels A and B, so all three
# Listeria panels share one axis treatment; only Panel D is linear.
# ----------------------------------------------------------------------------
panel_B <- ggplot(df_panelC, aes(x = timepoint, y = pct, color = taxon,shape=pct>0)) +
  geom_jitter(position = position_jitter(width = 0.15, height = 0, seed = 1),
              size = 3, alpha = 0.9) +
  scale_color_manual(values = st_colors_species, breaks = names(st_colors_species),
                     labels = st_labels_species, name = "Species") +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.1, base = 10),
                     breaks = c(0, 1, 10, 100)) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  guides(color = guide_legend(override.aes = list(shape = 16))) +
  facet_wrap(~ level, nrow = 1) +
  labs(x = NULL, y = "Relative abundance (% reads) log10") +
  theme_classic(base_size = 14) +
  theme(axis.text.x      = element_text(family = "Helvetica", colour = "black", size = 14),
        axis.text.y      = element_text(family = "Helvetica", colour = "black", size = 14),
        axis.title.y     = element_text(margin = margin(r = 12)),
        legend.text      = element_text(face = "italic", family = "Helvetica", colour = "black", size = 14),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey", color = NA))
ggsave("panel_B.pdf",panel_B,width = 12, height = 5)
# ----------------------------------------------------------------------------
# Panel C: Background genus, linear scale
# ----------------------------------------------------------------------------
panel_C <- ggplot(df_genus, aes(x = timepoint, y = pct, color = taxon,shape=pct>0)) +
  geom_jitter(position = position_jitter(width = 0.20, height = 0.1, seed = 1),
              size = 3, alpha = 0.9) +
  scale_color_manual(values = genus_colors, breaks = names(genus_colors),
                     name = "Genus") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  guides(color = guide_legend(override.aes = list(shape = 16))) +
  facet_wrap(~ level, nrow = 1) +
  labs(x = NULL, y = "Relative abundance (% reads)") +
  theme_classic(base_size = 14) +
  theme(axis.text.x      = element_text(family = "Helvetica", colour = "black", size = 14),
        axis.text.y      = element_text(family = "Helvetica", colour = "black", size = 14),
        axis.title.y     = element_text(margin = margin(r = 12)),
        legend.text      = element_text(face = "italic", family = "Helvetica", colour = "black", size = 14),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey", color = NA))
ggsave("panel_C.pdf",panel_D,width = 12, height = 5)
# ----------------------------------------------------------------------------
# Combine: Panel A, B, C,  stacked top to bottom, each keeping its own legend
# ----------------------------------------------------------------------------
fig <- panel_A / panel_B / panel_C + plot_annotation(tag_levels = "A")

fig

ggsave("Fig2-3panels_revised.pdf", fig, width = 14, height = 14)
