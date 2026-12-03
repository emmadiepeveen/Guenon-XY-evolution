# Sequence class map of each Y with segmental duplications, palindromes, genes and the five
# ampliconic gene families (A), and the proportion of each class per species (B, inset).
# Inputs: results/ of seq_class_annotation.ipynb, and the M. fascicularis Y sequence classes of
# Zhang et al. (2025), which replace the macaque classes and palindromes of the pipeline.

library(tidyverse)
library(patchwork)

seqclass_file     <- "results/Y_sequence_classes.tsv"
palindrome_file   <- "results/Y_palindromes.tsv"
sd_file           <- "results/Y_segmental_duplications.tsv"
genes_file        <- "results/Y_genes.tsv"
macfas_class_file <- "T2T-MFA8v1.1.chrY_sequence_class.bed"

species_map <- c("Allenopithecus_nigroviridis" = "ANI", "Allochrocebus_solatus" = "ASO",
                 "Cercopithecus_cephus" = "CCE", "Cercopithecus_pogonias" = "CPO",
                 "Erythrocebus_patas" = "EPA", "Macaca_fascicularis" = "MacFas")
species_labels <- c(ANI = "A. nigroviridis", ASO = "A. solatus", CCE = "C. cephus",
                    CPO = "C. pogonias", EPA = "E. patas", MacFas = "M. fascicularis")

# ----------------------------------------------------------------------
# 1. Data
# ----------------------------------------------------------------------
df <- read_tsv(seqclass_file, show_col_types = FALSE) %>%
  mutate(Class = case_when(
    Class %in% c("satellite", "alpha_satellite", "simple_repeat") ~ "Satellite",
    Class == "Unclassified" ~ "Other",
    TRUE ~ Class
  ))

pal_df <- read_tsv(palindrome_file, show_col_types = FALSE) %>%
  rename(Species = species, Y_chromosome_name = chrom, Start = start, End = end)

sd <- read_tsv(sd_file, show_col_types = FALSE) %>%
  filter(chrom == partner_chrom) %>%                  # intrachromosomal (Y-Y) only
  mutate(Species = recode(species, !!!species_map))

genes <- read_tsv(genes_file, show_col_types = FALSE) %>%
  mutate(Species = recode(Species, !!!species_map))

# macaque: sequence classes and palindromes from Zhang et al. (2025) instead of this pipeline
macfas_class <- read_tsv(macfas_class_file, show_col_types = FALSE,
                         col_names = c("chrom", "Start", "End", "Class")) %>%
  transmute(Species = "MacFas", Y_chromosome_name = "NC_132903.1", Start, End,
            Class = case_when(
              Class %in% c("Satellites", "Alpha satellite") ~ "Satellite",
              Class == "Ancestral" ~ "X-degenerate",
              TRUE ~ Class
            ))
df <- df %>% filter(Species != "MacFas") %>% bind_rows(macfas_class)

macfas_pal <- tribble(
  ~start1,   ~end1,     ~start2,   ~end2,
  10257996,  10305238,  10400495,  10447735,
  10437261,  10521133,  10566783,  10650716,
  11867769,  11887766,  12088966,  12109035,
  11881963,  11904144,  12088966,  12111173,
  11898341,  11920527,  12088966,  12111173,
  11914723,  11936909,  12088966,  12111173,
  11931106,  11953288,  12088966,  12111173,
  11947484,  11969676,  12088966,  12111173,
  11963870,  11984152,  12090912,  12111173,
  13044440,  13099552,  13175788,  13231285
) %>%
  transmute(Species = "MacFas", Y_chromosome_name = "NC_132903.1", Start = start1, End = end2)
pal_df <- pal_df %>% filter(Species != "MacFas") %>% bind_rows(macfas_pal)

# ampliconic gene family of each gene copy (macaque copies by their locus ID)
family_names <- c("CDY", "DAZ", "HSFY", "RBMY", "TSPY")
macfas_loci_to_family <- tribble(
  ~Gene_Name,      ~Family,
  "LOC141409533",  "CDY",
  "LOC141409534",  "CDY",
  "LOC141409523",  "DAZ",
  "LOC141409531",  "DAZ",
  "LOC141409522",  "HSFY",
  "LOC141409552",  "HSFY",
  "LOC141409553",  "HSFY",
  "LOC141409556",  "RBMY",
  "LOC141409567",  "RBMY",
  "LOC141409524",  "TSPY",
  "LOC141409525",  "TSPY",
  "LOC141409526",  "TSPY",
  "LOC141409527",  "TSPY",
  "LOC141409528",  "TSPY",
  "LOC141409529",  "TSPY",
  "LOC141409530",  "TSPY",
  "LOC141409557",  "TSPY",
  "LOC141409568",  "TSPY"
)

genes <- genes %>%
  mutate(Family = case_when(
    str_detect(Gene_Name, "^CDY")  ~ "CDY",
    str_detect(Gene_Name, "^DAZ")  ~ "DAZ",
    str_detect(Gene_Name, "^HSFY") ~ "HSFY",
    str_detect(Gene_Name, "^RBMY") ~ "RBMY",
    str_detect(Gene_Name, "^TSPY") ~ "TSPY",
    TRUE ~ NA_character_
  )) %>%
  left_join(macfas_loci_to_family, by = "Gene_Name", suffix = c("", "_macfas")) %>%
  mutate(Family = if_else(Species == "MacFas" & !is.na(Family_macfas), Family_macfas, Family)) %>%
  select(-Family_macfas)

# ----------------------------------------------------------------------
# 2. Colours and track positions
# ----------------------------------------------------------------------
class_colors <- c("PAR" = "lightgreen", "X-degenerate" = "yellow", "Ampliconic" = "lightblue",
                  "Satellite" = "brown", "Other" = "gray")
class_levels <- names(class_colors)

unmatched <- df %>% filter(!Class %in% class_levels) %>% distinct(Class)
if (nrow(unmatched) > 0)
  warning("Classes missing from class_colors: ", paste(unmatched$Class, collapse = ", "))

track_height <- 0.16
track_gap    <- 0.05
family_tops    <- -0.10 - track_gap - (seq_along(family_names) - 1) * (track_height + track_gap)
family_bottoms <- family_tops - track_height

track_y <- tibble(
  track = c("Seq. class", "Seg. dups", "Palindromes", "Genes", family_names),
  ymin  = c(1.00, 0.55, 0.20, -0.10, family_bottoms),
  ymax  = c(1.40, 0.80, 0.45,  0.10, family_tops)
)

seq_df <- df %>% mutate(fill_class = factor(Class, levels = class_levels))

chrom_df <- df %>%
  group_by(Species) %>%
  summarise(start = min(Start), end = max(End), .groups = "drop")

family_baseline <- chrom_df %>%
  crossing(track = family_names) %>%
  left_join(track_y, by = "track") %>%
  mutate(y = (ymin + ymax) / 2)

family_df <- genes %>%
  filter(!is.na(Family)) %>%
  left_join(track_y, by = c("Family" = "track"))

# ----------------------------------------------------------------------
# 3. A: sequence class map
# ----------------------------------------------------------------------
class <- ggplot() +
  geom_rect(data = seq_df,
            aes(xmin = Start, xmax = End, ymin = 1.00, ymax = 1.40, fill = fill_class)) +
  geom_rect(data = chrom_df,
            aes(xmin = start, xmax = end, ymin = 1.00, ymax = 1.40),
            fill = NA, colour = "black", linewidth = 0.3) +
  geom_rect(data = sd,
            aes(xmin = start, xmax = end, ymin = 0.55, ymax = 0.80),
            fill = "#2B4C8C") +
  geom_rect(data = pal_df,
            aes(xmin = Start, xmax = End, ymin = 0.20, ymax = 0.45),
            fill = "blue") +
  geom_rect(data = genes,
            aes(xmin = Start, xmax = End, ymin = -0.10, ymax = 0.10),
            fill = "#238B45") +
  geom_segment(data = family_baseline,
               aes(x = start, xend = end, y = y, yend = y),
               colour = "grey70", linewidth = 0.3) +
  geom_segment(data = family_df,
               aes(x = (Start + End) / 2, xend = (Start + End) / 2, y = ymin, yend = ymax),
               colour = "black", linewidth = 0.5) +
  facet_grid(Species ~ ., switch = "y", labeller = labeller(Species = species_labels)) +
  scale_fill_manual(values = class_colors, name = "Sequence class", drop = FALSE) +
  scale_y_continuous(breaks = (track_y$ymin + track_y$ymax) / 2,
                     labels = track_y$track,
                     limits = c(min(track_y$ymin) - 0.1, 2.0)) +
  scale_x_continuous(position = "top",
                     labels = function(x) x / 1e6,
                     name = "Position (Mb)",
                     breaks = seq(0, 20e6, by = 5e6),
                     expand = expansion(mult = c(0.01, 0.01))) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position         = "inside",
    legend.position.inside  = c(0.97, 0.04),   # bottom right of the plot
    legend.justification    = c(1, 0),
    legend.background       = element_rect(fill = "white", colour = NA),
    axis.line.x.top         = element_line(colour = "black", linewidth = 0.8),
    axis.ticks.x.top        = element_line(colour = "black", linewidth = 0.6),
    axis.ticks.length.x.top = unit(2.5, "mm"),
    axis.text.x.top         = element_text(size = 26),
    axis.title.x.top        = element_text(size = 26),
    axis.text.y             = element_text(size = 26),
    strip.text.y.left       = element_text(size = 32, face = "italic", angle = 0, hjust = 1, vjust = 0.75),
    legend.title            = element_text(size = 36),
    legend.text             = element_text(size = 32),
    panel.grid              = element_blank(),
    axis.title.y            = element_blank(),
    axis.ticks.y            = element_blank(),
    panel.spacing.y         = unit(0.6, "lines")
  )

ggsave("guenon_sequence_classes_withSD.pdf", class, width = 48, height = 33)

# ----------------------------------------------------------------------
# 4. B: proportion of each sequence class per species
# ----------------------------------------------------------------------
bar_levels <- c("Other", "Satellite", "Ampliconic", "X-degenerate", "PAR")
species_names <- c(MacFas = "M. fascicularis", EPA = "E. patas", CPO = "C. pogonias",   # bar order, top to bottom
                   CCE = "C. cephus", ASO = "A. solatus", ANI = "A. nigroviridis")

class_prop <- df %>%
  mutate(width = End - Start) %>%
  group_by(Species, Class) %>%
  summarise(total_bp = sum(width), .groups = "drop") %>%
  group_by(Species) %>%
  mutate(prop = total_bp / sum(total_bp)) %>%
  ungroup() %>%
  mutate(Class = factor(Class, levels = bar_levels))

class_bar <- ggplot(class_prop, aes(x = Species, y = prop, fill = Class)) +
  geom_col(width = 0.6, colour = "black", linewidth = 0.8,
           position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = class_colors, name = "Sequence class", drop = FALSE) +
  scale_x_discrete(limits = rev(names(species_names)), labels = species_names) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  labs(x = NULL, y = "Relative proportion") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank())

ggsave("guenon_sequence_class_proportions.pdf", class_bar, width = 8, height = 6)

# ----------------------------------------------------------------------
# 5. Combined figure: A with B as inset
# ----------------------------------------------------------------------
class_bar_inset <- class_bar +
  theme(legend.position = "none",
        axis.text.x     = element_text(size = 20, face = "italic", angle = 45, hjust = 1, vjust = 1),
        axis.text.y     = element_text(size = 20),
        axis.title.y    = element_text(size = 22),
        plot.background = element_rect(fill = "white", colour = NA))

combined <- class +
  inset_element(class_bar_inset, left = 0.78, right = 1.00, bottom = 0.58, top = 0.98,
                align_to = "panel") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 40, face = "bold"))

ggsave("guenon_sequence_classes_withSD_inset.pdf", combined, width = 36, height = 33)
ggsave("guenon_sequence_classes_withSD_inset.png", combined, width = 36, height = 28, dpi = 300, bg = "white")
