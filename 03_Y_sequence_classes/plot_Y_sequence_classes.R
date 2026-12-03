# Sequence class map of each Y (with segmental duplications, palindromes, genes and the five
# ampliconic gene families), with an inset of the proportion of each class per species.
# Inputs: results/ of seq_class_annotation.ipynb, and the M. fascicularis Y sequence classes of
# Zhang et al. (2025), which replace the macaque classes and palindromes of the pipeline.

library(tidyverse)
library(patchwork)

MACFAS_CLASS_FILE <- "T2T-MFA8v1.1.chrY_sequence_class.bed"
OUTPUT            <- "guenon_sequence_classes"

species_map <- c(Allenopithecus_nigroviridis = "ANI", Allochrocebus_solatus = "ASO", Cercopithecus_cephus = "CCE",
                 Cercopithecus_pogonias = "CPO", Erythrocebus_patas = "EPA", Macaca_fascicularis = "MacFas")
species_labels <- c(ANI = "A. nigroviridis", ASO = "A. solatus", CCE = "C. cephus", CPO = "C. pogonias",
                    EPA = "E. patas", MacFas = "M. fascicularis")
class_colors <- c("PAR" = "lightgreen", "X-degenerate" = "yellow", "Ampliconic" = "lightblue",
                  "Satellite" = "brown", "Other" = "gray")
family_names <- c("CDY", "DAZ", "HSFY", "RBMY", "TSPY")

# macaque loci of the ampliconic gene families
macfas_families <- read_csv("../02_Y_gene_annotation/02_ampliconic_genes/family_loci_y.csv", show_col_types = FALSE) %>%
  separate_longer_delim(Gene, ", ") %>%
  select(Gene_Name = Gene, Family_macfas = Family)

# ---- Data ----
classes <- read_tsv("results/Y_sequence_classes.tsv", show_col_types = FALSE) %>%
  filter(Species != "MacFas") %>%
  bind_rows(read_tsv(MACFAS_CLASS_FILE, col_names = c("chrom", "Start", "End", "Class"), show_col_types = FALSE) %>%
              transmute(Species = "MacFas", Y_chromosome_name = "NC_132903.1", Start, End,
                        Class = recode(Class, "Satellites" = "Satellite", "Alpha satellite" = "Satellite",
                                       "Ancestral" = "X-degenerate"))) %>%
  mutate(Class = case_when(Class %in% c("satellite", "alpha_satellite") ~ "Satellite",
                           Class == "Unclassified" ~ "Other",
                           TRUE ~ Class))

# macaque palindromes (start of arm 1 to end of arm 2)
macfas_pal <- tribble(
  ~Start,    ~End,
  10257996,  10447735,
  10437261,  10650716,
  11867769,  12109035,
  11881963,  12111173,
  11898341,  12111173,
  11914723,  12111173,
  11931106,  12111173,
  11947484,  12111173,
  11963870,  12111173,
  13044440,  13231285)
palindromes <- read_tsv("results/Y_palindromes.tsv", show_col_types = FALSE) %>%
  transmute(Species = species, Start = start, End = end) %>%
  filter(Species != "MacFas") %>%
  bind_rows(mutate(macfas_pal, Species = "MacFas"))

sd <- read_tsv("results/Y_segmental_duplications.tsv", show_col_types = FALSE) %>%
  filter(chrom == partner_chrom)                     # intrachromosomal (Y-Y) only

genes <- read_tsv("results/Y_genes.tsv", show_col_types = FALSE) %>%
  left_join(macfas_families, by = "Gene_Name") %>%
  mutate(Family = coalesce(if_else(Species == "MacFas", Family_macfas, NA_character_),
                           str_extract(Gene_Name, paste0("^(", paste(family_names, collapse = "|"), ")"))))

# ---- Tracks ----
track_height <- 0.16; track_gap <- 0.05
family_tops <- -0.10 - track_gap - (seq_along(family_names) - 1) * (track_height + track_gap)
track_y <- tibble(track = c("Seq. class", "Seg. dups", "Palindromes", "Genes", family_names),
                  ymin  = c(1.00, 0.55, 0.20, -0.10, family_tops - track_height),
                  ymax  = c(1.40, 0.80, 0.45,  0.10, family_tops))

chrom_df <- classes %>% group_by(Species) %>% summarise(start = min(Start), end = max(End))
family_baseline <- chrom_df %>% crossing(track = family_names) %>%
  left_join(track_y, by = "track") %>% mutate(y = (ymin + ymax) / 2)
family_df <- genes %>% filter(!is.na(Family)) %>% left_join(track_y, by = c("Family" = "track"))

# ---- A: sequence class map ----
class_map <- ggplot() +
  geom_rect(data = classes, aes(xmin = Start, xmax = End, ymin = 1.00, ymax = 1.40,
                                fill = factor(Class, levels = names(class_colors)))) +
  geom_rect(data = chrom_df, aes(xmin = start, xmax = end, ymin = 1.00, ymax = 1.40),
            fill = NA, colour = "black", linewidth = 0.3) +
  geom_rect(data = sd, aes(xmin = start, xmax = end, ymin = 0.55, ymax = 0.80), fill = "#2B4C8C") +
  geom_rect(data = palindromes, aes(xmin = Start, xmax = End, ymin = 0.20, ymax = 0.45), fill = "blue") +
  geom_rect(data = genes, aes(xmin = Start, xmax = End, ymin = -0.10, ymax = 0.10), fill = "#238B45") +
  geom_segment(data = family_baseline, aes(x = start, xend = end, y = y, yend = y), colour = "grey70", linewidth = 0.3) +
  geom_segment(data = family_df, aes(x = (Start + End) / 2, xend = (Start + End) / 2, y = ymin, yend = ymax),
               colour = "black", linewidth = 0.5) +
  facet_grid(Species ~ ., switch = "y", labeller = labeller(Species = species_labels)) +
  scale_fill_manual(values = class_colors, name = "Sequence class", drop = FALSE) +
  scale_y_continuous(breaks = (track_y$ymin + track_y$ymax) / 2, labels = track_y$track,
                     limits = c(min(track_y$ymin) - 0.1, 2.0)) +
  scale_x_continuous(position = "top", labels = function(x) x / 1e6, name = "Position (Mb)",
                     breaks = seq(0, 20e6, by = 5e6), expand = expansion(mult = c(0.01, 0.01))) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "inside", legend.position.inside = c(0.97, 0.04), legend.justification = c(1, 0),
        legend.background = element_rect(fill = "white", colour = NA),
        axis.line.x.top = element_line(colour = "black", linewidth = 0.8),
        axis.ticks.x.top = element_line(colour = "black", linewidth = 0.6),
        axis.ticks.length.x.top = unit(2.5, "mm"),
        axis.text.x.top = element_text(size = 26), axis.title.x.top = element_text(size = 26),
        axis.text.y = element_text(size = 26),
        strip.text.y.left = element_text(size = 32, face = "italic", angle = 0, hjust = 1, vjust = 0.75),
        legend.title = element_text(size = 36), legend.text = element_text(size = 32),
        panel.grid = element_blank(), axis.title.y = element_blank(), axis.ticks.y = element_blank(),
        panel.spacing.y = unit(0.6, "lines"))

# ---- B: proportion of each class per species (inset) ----
bar_order <- c("MacFas", "EPA", "CPO", "CCE", "ASO", "ANI")     # top to bottom
class_prop <- classes %>%
  group_by(Species, Class) %>% summarise(bp = sum(End - Start), .groups = "drop") %>%
  group_by(Species) %>% mutate(prop = bp / sum(bp)) %>% ungroup() %>%
  mutate(Class = factor(Class, levels = rev(names(class_colors))))

class_bar <- ggplot(class_prop, aes(x = Species, y = prop, fill = Class)) +
  geom_col(width = 0.6, colour = "black", linewidth = 0.8, position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = class_colors, drop = FALSE) +
  scale_x_discrete(limits = rev(bar_order), labels = species_labels) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  labs(x = NULL, y = "Relative proportion") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), legend.position = "none",
        axis.text.x = element_text(size = 20, face = "italic", angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 20), axis.title.y = element_text(size = 22),
        plot.background = element_rect(fill = "white", colour = NA))

fig <- class_map +
  inset_element(class_bar, left = 0.78, right = 1.00, bottom = 0.58, top = 0.98, align_to = "panel") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 40, face = "bold"))

ggsave(paste0(OUTPUT, ".pdf"), fig, width = 36, height = 33)
ggsave(paste0(OUTPUT, ".png"), fig, width = 36, height = 28, dpi = 300, bg = "white")
