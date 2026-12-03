# Orthologous Y genes across guenons, macaque and apes.
#   A: number of genes shared by 1-13 species
#   B: number of genes shared within Cercopithecinae and within apes
#   C: heatmap of presence and copy number status per species
#
# Input: the orthogroup presence table (04_comparative/02_orthology, Supplementary Table 8),
# one row per gene (Gene_name) and one column per species. Cell values:
#   copy number, optionally with (MC) multi-copy, (AM) ampliconic, (PAR)/(PAR2) in the PAR,
#   * identified by mapping (not liftover), ^ identified by gene prediction, $ putatively pseudogenised.
# Needs patchwork >= 1.3.0.

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tibble)
library(ggplot2)
library(ggnewscale)
library(patchwork)
library(grid)

INPUT  <- "~/Downloads/presence_table.xlsx"
OUTPUT <- "figure_orthologous_genes2.pdf"

species_order <- c("CCE", "CPO", "EPA", "ASO", "ANI", "MacFas", "SymSyn",     # top row first
                   "PonAbe", "PonPyg", "GorGor", "HomSap", "PanTro", "PanPan")
species_names <- c(ANI = "A. nigroviridis", ASO = "A. solatus", EPA = "E. patas", CPO = "C. pogonias",
                   CCE = "C. cephus", MacFas = "M. fascicularis", SymSyn = "S. syndactylus",
                   PonAbe = "P. abelii", PonPyg = "P. pygmaeus", GorGor = "G. gorilla",
                   HomSap = "H. sapiens", PanPan = "P. paniscus", PanTro = "P. troglodytes")
groups <- c(ANI = "Cercopithecinae", ASO = "Cercopithecinae", EPA = "Cercopithecinae",
            CPO = "Cercopithecinae", CCE = "Cercopithecinae", MacFas = "Cercopithecinae",
            SymSyn = "Apes", PonAbe = "Apes", PonPyg = "Apes", GorGor = "Apes",
            HomSap = "Apes", PanPan = "Apes", PanTro = "Apes")

# genes in the X-degenerate region of the macaque Y, marked in every species where present
xdeg_genes <- c("DDX3Y", "KDM5D", "UTY", "TMSB4Y", "PRKY", "MXRA5-like", "NLGN4Y",
                "TXLNGY", "EIF1AY", "RPS4Y1", "AMELY", "Unchar-LOC4", "BCOR-like",
                "SRY", "TBL1Y", "USP9Y", "ZFY", "rplP-like", "Unchar-LOC3")

# ---- Sizes (text in pt, cell numbers in mm, cells in cm) ----
size_gene_labels <- 15; size_species_labels <- 18; size_cell_numbers <- 4.5
size_legend_text <- 20; size_legend_title <- 22
size_hist_axis_title <- 24; size_hist_axis_text <- 20; size_hist_strip <- 22; size_bar_numbers <- 7
cell_w_cm <- 0.60; cell_h_cm <- 0.98     # rectangle size
gap_x_cm  <- 0.36; gap_y_cm  <- 0.17     # white gap between genes / species
border_width <- 1.4                      # outline of mapping / gene prediction cells
tri_frac     <- 0.75                     # triangle size, fraction of the cell
legend_gap_cm <- 5
hist_h_cm <- 12; hist_gap_cm <- 3; hist_A_frac <- 0.5

# ---- Colours ----
color_single_copy <- "#F0E442"; color_multicopy <- "#0072B2"
amp_low <- "#FDE0DD"; amp_high <- "#7A0177"
color_par <- "#009E73"; color_xdeg <- "grey40"; color_pseudo <- "#D55E00"
color_star_border <- "#E69F00"; color_caret_border <- "#3A9AD9"
key_outline <- "grey75"

status_colors <- c("Absent" = "white", "Single copy" = color_single_copy, "Multicopy" = color_multicopy)
marker_colors <- c("Overlaps the PAR"                     = color_par,
                   "X-degenerate region (macaque)"        = color_xdeg,
                   "Putatively pseudogenised"             = color_pseudo,
                   "Identified by mapping (not liftover)" = color_star_border,
                   "Identified by gene prediction"        = color_caret_border)

# ============================================================
# Data
# ============================================================
df <- read_excel(INPUT, col_types = "text") %>% filter(!is.na(Gene_name) & Gene_name != "")
df$gene_label <- factor(make.unique(df$Gene_name), levels = make.unique(df$Gene_name))

long_df <- df %>%
  select(gene_label, Gene_name, all_of(species_order)) %>%
  pivot_longer(all_of(species_order), names_to = "species", values_to = "value") %>%
  mutate(
    species     = factor(species, levels = rev(species_order)),
    value       = trimws(value),
    star        = coalesce(str_detect(value, "\\*"), FALSE),
    caret       = coalesce(str_detect(value, "\\^"), FALSE),
    dollar      = coalesce(str_detect(value, "\\$"), FALSE),
    value_clean = trimws(str_remove_all(value, "[*^$]")),
    n           = as.numeric(str_extract(value_clean, "^[0-9]+")),
    tags        = str_extract_all(value_clean, "\\(([A-Za-z0-9]+)\\)"),
    has_MC      = map_lgl(tags, ~ "(MC)" %in% .x),
    has_AM      = map_lgl(tags, ~ "(AM)" %in% .x),
    has_PAR     = map_lgl(tags, ~ any(.x %in% c("(PAR)", "(PAR2)"))),
    status      = factor(case_when(is.na(n) ~ "Absent", has_MC ~ "Multicopy", has_AM ~ "Ampliconic",
                                   n == 1 ~ "Single copy", n > 1 ~ "Ampliconic"),
                         levels = c("Absent", "Single copy", "Multicopy", "Ampliconic")),
    is_xdeg     = Gene_name %in% xdeg_genes & status != "Absent",
    label_text  = ifelse(status %in% c("Multicopy", "Ampliconic"), as.character(n), ""),
    label_color = ifelse(status == "Ampliconic" & n <= 4, "black", "white"),
    group       = groups[as.character(species)]
  ) %>%
  select(-tags)

missing_xdeg <- setdiff(xdeg_genes, long_df$Gene_name)
if (length(missing_xdeg) > 0) warning("X-degenerate genes not in Gene_name: ", paste(missing_xdeg, collapse = ", "))

# ============================================================
# C: heatmap, split over two rows
# ============================================================
n_sp      <- length(species_order)
n_genes   <- nlevels(long_df$gene_label)
split_at  <- ceiling(n_genes / 2)
long_df <- long_df %>%
  mutate(x = as.numeric(gene_label), y = as.numeric(species), panel = ifelse(x <= split_at, "top", "bottom"))

# ampliconic genes in bold italic, others italic
ampliconic_genes <- unique(as.character(long_df$gene_label[long_df$status == "Ampliconic"]))
gene_labels_expr <- as.expression(lapply(levels(long_df$gene_label), function(g)
  if (g %in% ampliconic_genes) bquote(bolditalic(.(g))) else bquote(italic(.(g)))))
species_labels <- species_names[levels(long_df$species)]

col_unit_cm <- cell_w_cm + gap_x_cm
row_unit_cm <- cell_h_cm + gap_y_cm
cell_w <- cell_w_cm / col_unit_cm        # cell size in grid units
cell_h <- cell_h_cm / row_unit_cm
amp_limits <- range(long_df$n[long_df$status == "Ampliconic"], na.rm = TRUE)   # same scale in both rows

# corner triangles: upper right (PAR, or X-degenerate if not PAR) and lower left (pseudogene)
triangle <- function(x, y, id, corner) {
  sx <- if (corner == "ur") 1 else -1
  tibble(tri_id = id,
         tx = x + sx * c(cell_w / 2, cell_w / 2 - cell_w * tri_frac, cell_w / 2),
         ty = y + sx * c(cell_h / 2, cell_h / 2, cell_h / 2 - cell_h * tri_frac))
}
build_triangles <- function(sel, corner) {
  if (nrow(sel) == 0) return(tibble(tri_id = integer(), tx = numeric(), ty = numeric(), panel = character()))
  sel <- mutate(sel, tri_id = row_number())
  pmap_dfr(list(sel$x, sel$y, sel$tri_id), triangle, corner = corner) %>%
    left_join(select(sel, tri_id, panel), by = "tri_id")
}
par_tri    <- build_triangles(filter(long_df, has_PAR), "ur")
xdeg_tri   <- build_triangles(filter(long_df, is_xdeg & !has_PAR), "ur")
pseudo_tri <- build_triangles(filter(long_df, dollar), "ll")

# legend keys at the real cell size
cm_off <- function(v) unit(0.5, "npc") + unit(v, "cm")
draw_key_cell <- function(data, params, size) {
  rectGrob(width = unit(cell_w_cm, "cm"), height = unit(cell_h_cm, "cm"),
           gp = gpar(fill = data$fill, col = ifelse(data$fill %in% c("white", "#FFFFFF"), key_outline, NA), lwd = 0.6))
}
draw_key_marker <- function(data, params, size) {
  col <- data$colour; w <- cell_w_cm; h <- cell_h_cm
  if (col %in% c(color_par, color_xdeg, color_pseudo)) {
    s <- if (col == color_pseudo) -1 else 1
    polygonGrob(x = cm_off(s * c(w / 2, w / 2 - w * tri_frac, w / 2)),
                y = cm_off(s * c(h / 2, h / 2, h / 2 - h * tri_frac)), gp = gpar(fill = col, col = NA))
  } else {
    rectGrob(width = unit(w, "cm"), height = unit(h, "cm"), gp = gpar(fill = NA, col = col, lwd = border_width * .pt))
  }
}

make_heatmap <- function(which_panel) {
  d       <- filter(long_df, panel == which_panel)
  x_start <- if (which_panel == "top") 1 else split_at + 1
  brks    <- seq(x_start, min(x_start + split_at - 1, n_genes))
  legend_df <- tibble(x = x_start, y = 1, marker = factor(names(marker_colors), levels = names(marker_colors)))
  tri <- function(t, fill) geom_polygon(data = filter(t, panel == which_panel),
                                        aes(x = tx, y = ty, group = tri_id), fill = fill, color = NA)

  ggplot() +
    geom_tile(data = filter(d, status != "Ampliconic"), aes(x = x, y = y, fill = status),
              width = cell_w, height = cell_h, color = NA, key_glyph = draw_key_cell) +
    scale_fill_manual(values = status_colors, breaks = names(status_colors), name = "Copy number status",
                      drop = FALSE, guide = guide_legend(order = 1)) +
    new_scale_fill() +
    geom_tile(data = filter(d, status == "Ampliconic"), aes(x = x, y = y, fill = n),
              width = cell_w, height = cell_h, color = NA) +
    scale_fill_gradient(low = amp_low, high = amp_high, trans = "log10", limits = amp_limits,
                        name = "Ampliconic\ncopy number",
                        guide = guide_colourbar(order = 2, barheight = unit(5, "cm"), barwidth = unit(cell_w_cm, "cm"))) +
    geom_text(data = d, aes(x = x, y = y, label = label_text, color = label_color), size = size_cell_numbers) +
    scale_color_identity() +
    tri(par_tri, color_par) + tri(xdeg_tri, color_xdeg) + tri(pseudo_tri, color_pseudo) +
    geom_tile(data = filter(d, star), aes(x = x, y = y), width = cell_w, height = cell_h,
              fill = NA, color = color_star_border, linewidth = border_width) +
    geom_tile(data = filter(d, caret), aes(x = x, y = y), width = cell_w + 0.08, height = cell_h + 0.08,
              fill = NA, color = color_caret_border, linewidth = border_width) +
    new_scale_colour() +                  # invisible layer that only creates the "Annotations" legend
    geom_point(data = legend_df, aes(x = x, y = y, colour = marker), alpha = 0, key_glyph = draw_key_marker) +
    scale_colour_manual(values = marker_colors, name = "Annotations", guide = guide_legend(order = 3)) +
    scale_x_continuous(breaks = brks, labels = gene_labels_expr[brks], position = "top") +
    scale_y_continuous(breaks = seq_len(n_sp), labels = species_labels) +
    coord_cartesian(xlim = c(x_start - 0.6, x_start + split_at - 0.4), ylim = c(0.4, n_sp + 0.6),
                    expand = FALSE, clip = "off") +
    theme_minimal(base_size = 13) +
    theme(axis.text.x = element_text(angle = 45, hjust = 0, vjust = 0, size = size_gene_labels),
          axis.text.y = element_text(face = "italic", size = size_species_labels),
          axis.title = element_blank(), panel.grid = element_blank(),
          legend.text = element_text(size = size_legend_text),
          legend.title = element_text(size = size_legend_title, face = "bold"),
          legend.key.width = unit(cell_w_cm + 0.3, "cm"), legend.key.height = unit(cell_h_cm + 0.25, "cm"),
          legend.spacing.y = unit(0.6, "cm"))
}

panel_w_cm <- (split_at + 0.2) * col_unit_cm
panel_h_cm <- (n_sp + 0.2) * row_unit_cm

# ============================================================
# A and B: histograms
# ============================================================
hist_theme <- theme_minimal(base_size = 16) +
  theme(panel.grid = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.x = element_line(colour = "grey40"),
        axis.title = element_text(size = size_hist_axis_title),
        axis.title.y = element_text(size = size_hist_axis_title, margin = margin(r = 8)),
        axis.text.x = element_text(size = size_hist_axis_text),
        strip.text = element_text(face = "bold", size = size_hist_strip))
bar_edge_expand <- expansion(add = 0.4)    # baseline ends at the outer bar edges

hist_all <- long_df %>%
  group_by(gene_label) %>% summarise(n_species = sum(status != "Absent"), .groups = "drop") %>%
  count(n_species, name = "n_genes") %>%
  complete(n_species = 1:n_sp, fill = list(n_genes = 0))

p_all <- ggplot(hist_all, aes(x = n_species, y = n_genes)) +
  geom_col(fill = "#0072B2", width = 0.8) +
  geom_text(aes(label = n_genes), vjust = -0.5, size = size_bar_numbers) +
  scale_x_continuous(breaks = 1:n_sp, expand = bar_edge_expand) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Number of species the gene is present in", y = "Number of genes") +
  hist_theme

n_in_group <- table(groups)
hist_grp <- tibble(group = rep(names(n_in_group), n_in_group), n_species = unlist(lapply(n_in_group, seq_len))) %>%
  left_join(long_df %>%
              group_by(group, gene_label) %>% summarise(n_species = sum(status != "Absent"), .groups = "drop") %>%
              filter(n_species > 0) %>%            # genes absent in the whole group are not counted there
              count(group, n_species, name = "n_genes"),
            by = c("group", "n_species")) %>%
  replace_na(list(n_genes = 0)) %>%
  mutate(group = factor(group, levels = c("Cercopithecinae", "Apes")))

p_grp <- ggplot(hist_grp, aes(x = n_species, y = n_genes, fill = group)) +
  geom_col(width = 0.8, show.legend = FALSE) +
  geom_text(aes(label = n_genes), vjust = -0.5, size = size_bar_numbers) +
  scale_fill_manual(values = c("Cercopithecinae" = "#0072B2", "Apes" = "#D55E00")) +
  scale_x_continuous(breaks = scales::breaks_width(1), expand = bar_edge_expand) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  labs(x = "Number of species (within the group) the gene is present in", y = NULL) +
  hist_theme

# ============================================================
# Combined figure: A | B on top, C below
# ============================================================
plot_gap_cm <- 2 * 5.5 / 72.27 * 2.54     # space patchwork leaves between plots
hist_w_cm   <- panel_w_cm - plot_gap_cm - hist_gap_cm

fig <- free(p_all, type = "label", side = "l") + p_grp + make_heatmap("top") + make_heatmap("bottom") +
  plot_layout(design  = "A#B\nCCC\nDDD",
              widths  = unit(c(hist_w_cm * hist_A_frac, hist_gap_cm, hist_w_cm * (1 - hist_A_frac)), "cm"),
              heights = unit(c(hist_h_cm, panel_h_cm, panel_h_cm), "cm"),
              guides  = "collect") +
  plot_annotation(tag_levels = list(c("A", "B", "C", ""))) &
  theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5),
        plot.tag = element_text(size = 28, face = "bold"),
        legend.position = "right",
        legend.box.margin = margin(0, 0, 0, legend_gap_cm, unit = "cm"))

ggsave(OUTPUT, fig, width = panel_w_cm + 32, height = hist_h_cm + 2 * panel_h_cm + 24,
       units = "cm", limitsize = FALSE)
