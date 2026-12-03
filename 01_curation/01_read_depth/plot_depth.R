## Plot of mapping read depth across macaque sex chromosomes, of different guenons
library(tidyverse)

DEPTH_DIR <- "~/Downloads/guenon_seq_depth_macaque"

# macaque contigs used for mapping
x_contig <- "NC_088395.1"
y_contig <- "NC_132903.1"

# Species with no Y chromosome -- excluded from the Y plot
female_species <- c(
  "Cercopithecus_roloway",
  "Allochrocebus_lhoesti",
  "Cercopithecus_hamlyni"
)

# How many original 20kb windows to average together for plotting
# (5 -> 100kb bins, 10 -> 200kb bins, etc.). Bigger = smoother/less pointy.
# X chromosome is much longer than Y, so it gets a bigger bin size.
BIN_FACTOR_X <- 25   # 25 * 20kb = 500kb bins
BIN_FACTOR_Y <- 5    # 5  * 20kb = 100kb bins

# Just list your species here -- no need for the x/y contig columns anymore
# since every species was mapped against the same macaque X/Y contigs.
species_list <- c(
  "Cercopithecus_cephus",
  "Allochrocebus_solatus",
  "Erythrocebus_patas",
  "Allenopithecus_nigroviridis",
  "Cercopithecus_pogonias",
  "Cercopithecus_roloway",
  "Allochrocebus_lhoesti",
  "Cercopithecus_hamlyni"
)

# Read + normalize each species, then stack into one long dataframe
all_depth <- map_dfr(species_list, function(sp) {
  cat("Reading", sp, "\n")
  
  d <- read_tsv(
    file.path(DEPTH_DIR, paste0(sp, "_window20000.regions.bed.gz")),
    col_names = c("chr", "start", "end", "depth"),
    show_col_types = FALSE
  )
  
  # median autosomal depth for this species (excludes X and Y contigs)
  median_auto <- d %>%
    filter(!chr %in% c(x_contig, y_contig)) %>%
    summarise(m = median(depth)) %>%
    pull(m)
  
  d %>%
    filter(chr %in% c(x_contig, y_contig)) %>%
    mutate(
      species    = sp,
      norm_depth = depth / median_auto,           # coverage relative to autosomes
      chr_label  = if_else(chr == x_contig, "X", "Y")
    )
})

# Split into X and Y, dropping female species from the Y data
x_data <- all_depth %>% filter(chr_label == "X")
y_data <- all_depth %>% filter(chr_label == "Y", !species %in% female_species)

# Rebin into larger windows by averaging every BIN_FACTOR consecutive
# 20kb windows per species -- this is what smooths out the pointy steps.
rebin <- function(df, bin_factor) {
  df %>%
    group_by(species) %>%
    arrange(start, .by_group = TRUE) %>%
    mutate(bin = (row_number() - 1) %/% bin_factor) %>%
    group_by(species, bin) %>%
    summarise(
      start      = min(start),
      norm_depth = mean(norm_depth, na.rm = TRUE),
      .groups    = "drop"
    )
}

x_data <- rebin(x_data, BIN_FACTOR_X)
y_data <- rebin(y_data, BIN_FACTOR_Y)

# Colorblind-friendly, high-contrast palette with enough colors for all 8 species
species_colors <- c(
  "Cercopithecus_cephus"          = "#E41A1C",
  "Allochrocebus_solatus"         = "#377EB8",
  "Erythrocebus_patas"            = "#4DAF4A",
  "Allenopithecus_nigroviridis"   = "#984EA3",
  "Cercopithecus_pogonias"        = "#FF7F00",
  "Cercopithecus_roloway"         = "#A65628",
  "Allochrocebus_lhoesti"         = "#F781BF",
  "Cercopithecus_hamlyni"         = "#999999"
)

# --- X chromosome plot ---
p_x <- ggplot(x_data, aes(x = start, y = norm_depth, color = species)) +
  geom_step(linewidth = 0.6) +
  geom_hline(yintercept = 1,   linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey70") +
  scale_color_manual(values = species_colors) +
  labs(
    x = "Macaca fasicularis X chromosome position (bp)",
    y = "Normalized coverage",
    title = "X chromosome coverage across species",
    color = "Species"
  ) +
  theme_bw()

# --- Y chromosome plot ---
p_y <- ggplot(y_data, aes(x = start, y = norm_depth, color = species)) +
  geom_step(linewidth = 0.6) +
  geom_hline(yintercept = 1,   linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey70") +
  scale_color_manual(values = species_colors) +
  labs(
    x = "Macaca fasicularis Y chromosome position (bp)",
    y = "Normalized coverage",
    title = "Y chromosome coverage across species",
    color = "Species"
  ) +
  coord_cartesian(ylim = c(0, 8))+
  theme_bw()


p_x
p_y

ggsave(file.path(DEPTH_DIR, "all_species_X_coverage_overlapping.pdf"), p_x, width = 14, height = 6)
ggsave(file.path(DEPTH_DIR, "all_species_Y_coverage_overlapping.pdf"), p_y, width = 14, height = 6)
