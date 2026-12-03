# Synteny of the X (16 species) and Y (13 species) between species that are neighbours in the
# phylogeny, from the halSynteny blocks (run_cactus.sh synteny). Blocks ≥10 kb are drawn as curved
# ribbons between the chromosomes, blue when in the same orientation and orange when inverted.

library(tidyverse)

PSL_DIR   <- "Final_Synteny_v3"      # halSynteny .psl files of the X and Y
OUT_DIR   <- "."
MIN_BLOCK <- 10000
COLOURS   <- c("Same" = "#4393c3", "Inverted" = "#D55E00")

# smoothstep curve between two points (straight line when y0 == y1)
smooth_edge <- function(x0, y0, x1, y1, n) {
  t <- seq(0, 1, length.out = n)
  tibble(x = x0 + (x1 - x0) * t, y = y0 + (y1 - y0) * t^2 * (3 - 2 * t))
}

# ribbon polygon for one synteny block; crossed corners for an inverted block
ribbon <- function(ref_s, ref_e, tar_s, tar_e, ref_y, tar_y, inverted, n) {
  if (inverted) {
    cx <- c(tar_s, tar_e, ref_s, ref_e); cy <- c(tar_y, tar_y, ref_y, ref_y)
  } else {
    cx <- c(tar_s, ref_s, ref_e, tar_e); cy <- c(tar_y, ref_y, ref_y, tar_y)
  }
  map2_dfr(1:4, c(2, 3, 4, 1), ~ smooth_edge(cx[.x], cy[.x], cx[.y], cy[.y], n))
}

plot_synteny <- function(chrom, sp_order, x_title, w, h, curve_n = 30) {
  # blocks between each species (query) and the next one (target), top to bottom
  blocks <- map2_dfr(head(sp_order, -1), sp_order[-1], function(q, t) {
    psl <- read.table(file.path(PSL_DIR, sprintf("%s_vs_%s_%s_v3.psl", q, t, tolower(chrom))),
                      sep = "\t", fill = TRUE, comment.char = "#")
    tibble(ref_sp = q, tar_sp = t, refstart = psl$V12, refend = psl$V13, tarstart = psl$V16,
           tarend = psl$V17, q_size = psl$V11, t_size = psl$V15, inverted = str_detect(psl$V9, "-"))
  }) %>%
    filter(abs(refend - refstart) >= MIN_BLOCK)

  # one chromosome per species, first species on top
  chroms <- bind_rows(transmute(blocks, species = ref_sp, size = q_size),
                      transmute(blocks, species = tar_sp, size = t_size)) %>%
    group_by(species) %>% summarise(size = max(size)) %>%
    mutate(y = 2 * (match(species, rev(sp_order)) - 1),
           label = sub("^(.)[^_]*_", "\\1. ", species))
  y_of <- setNames(chroms$y, chroms$species)

  ribbons <- blocks %>%
    mutate(id = row_number(),
           up    = y_of[tar_sp] > y_of[ref_sp],               # ribbons start at the facing edge of each chromosome
           ref_y = y_of[ref_sp] + if_else(up, 0.1, 0),
           tar_y = y_of[tar_sp] + if_else(up, 0, 0.1)) %>%
    pmap_dfr(function(id, refstart, refend, tarstart, tarend, ref_y, tar_y, inverted, ...)
      ribbon(refstart + 1, refend + 1, tarstart + 1, tarend + 1, ref_y, tar_y, inverted, curve_n) %>%
        mutate(group = id, fill = if (inverted) "Inverted" else "Same"))

  p <- ggplot() +
    geom_rect(data = chroms, aes(xmin = 1, xmax = size, ymin = y, ymax = y + 0.10),
              fill = "grey85", colour = "black", linewidth = 0.2) +
    geom_text(data = chroms, aes(x = -2e6, y = y, label = label), size = 3, hjust = 1, fontface = "italic") +
    geom_polygon(data = ribbons, aes(x = x, y = y, group = group, fill = fill), alpha = 0.5) +
    scale_fill_manual(values = COLOURS) +
    scale_x_continuous(name = x_title, breaks = scales::breaks_width(10e6),
                       labels = function(v) scales::comma(v / 1e6), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.05))) +
    coord_cartesian(xlim = c(0, max(chroms$size)), clip = "off") +
    theme(plot.margin = margin(5.5, 5.5, 5.5, 160),
          panel.background = element_blank(),
          axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.title.x = element_text(size = 10), axis.text.x = element_text(size = 8),
          axis.ticks.x = element_line(linewidth = 0.3),
          axis.line.x = element_line(linewidth = 0.4, colour = "black"),
          legend.position = "bottom")
  ggsave(file.path(OUT_DIR, sprintf("%s_chromosome_synteny_v3.pdf", tolower(chrom))), p, width = w, height = h)
  p
}

# species in phylogenetic order, top to bottom
plot_synteny("X", c("Cercopithecus_cephus", "Cercopithecus_roloway", "Cercopithecus_pogonias",
                    "Cercopithecus_hamlyni", "Erythrocebus_patas", "Allochrocebus_lhoesti",
                    "Allochrocebus_solatus", "Allenopithecus_nigroviridis", "Macaca_fascicularis",
                    "Symphalangus_syndactylus", "Pongo_abelii", "Pongo_pygmaeus", "Gorilla_gorilla",
                    "Homo_sapiens", "Pan_troglodytes", "Pan_paniscus"),
             x_title = "X chromosome Position (Mb)", w = 8, h = 7)

plot_synteny("Y", c("Cercopithecus_cephus", "Cercopithecus_pogonias", "Erythrocebus_patas",
                    "Allochrocebus_solatus", "Allenopithecus_nigroviridis", "Macaca_fascicularis",
                    "Symphalangus_syndactylus", "Pongo_abelii", "Pongo_pygmaeus", "Gorilla_gorilla",
                    "Homo_sapiens", "Pan_troglodytes", "Pan_paniscus"),
             x_title = "Position (Mb)", w = 13, h = 7)
