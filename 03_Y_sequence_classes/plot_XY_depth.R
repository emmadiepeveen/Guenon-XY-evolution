# =============================================================================
# Plot long-read depth (mosdepth --by windows) along the X and Y chromosomes,
# with the median autosomal depth as a reference line.
#
# Expected depths in a male (D = autosomal median):
#   autosomes ................................. D
#   X-specific / X-degenerate Y (1 copy) ...... ~D/2   (dashed line)
#   PAR assembled on both X and Y ............. ~D/2 on each (reads split)
#   PAR assembled on the Y only ............... ~D     (all reads land on Y)
#
# Note: mosdepth was run without -Q, so MAPQ-0 reads are counted. Reads from
# PAR copies present on both X and Y are therefore split between them.
# =============================================================================

library(ggplot2)

# ---- Settings ---------------------------------------------------------------
depth_file <- "Allochrocebus_solatus_new_window20000.regions.bed.gz"
chr_x      <- "ASOX"
chr_y      <- "ASOY"

# Sequences used for the autosomal median: everything that is not X, Y or
# mitochondrial and is at least this long (drops unplaced scaffolds).
min_autosome_len <- 10e6
exclude_chroms   <- c(chr_x, chr_y, "chrM", "MT", "ASOM")

# Cap the y-axis at this multiple of the autosomal median, so satellite and
# ampliconic spikes don't flatten everything else. Use NULL for no cap.
y_cap <- 3

# Optional shaded regions (positions in bp). Add or remove rows as needed.
highlights <- data.frame(
  chrom = c("ASOY"),
  start = c(0),
  end   = c(390000),
  label = c("placed scaffold")
)

out_pdf <- "ASO_XY_depth.pdf"

# ---- Load data --------------------------------------------------------------
d <- read.table(gzfile(depth_file), header = FALSE, sep = "\t",
                col.names = c("chrom", "start", "end", "depth"),
                colClasses = c("character", "numeric", "numeric", "numeric"))

chrom_len <- tapply(d$end, d$chrom, max)
autosomes <- names(chrom_len)[chrom_len >= min_autosome_len &
                              !(names(chrom_len) %in% exclude_chroms)]

# Ignore zero-depth windows (assembly gaps) when computing the median
auto_depth <- d$depth[d$chrom %in% autosomes & d$depth > 0]
auto_med   <- median(auto_depth)

cat("Sequences used as autosomes (", length(autosomes), "):\n", sep = "")
print(autosomes)
cat(sprintf("Median autosomal depth: %.1f\n\n", auto_med))

# ---- Plotting function ------------------------------------------------------
# chrom: chromosome name
# from, to: zoom window in Mb (NULL = whole chromosome)
# smooth: odd number of windows for a running median (0 = none)
plot_depth <- function(chrom, from = NULL, to = NULL, smooth = 0) {
  sub <- d[d$chrom == chrom, ]
  if (nrow(sub) == 0) stop("No windows found for ", chrom)
  sub$mid <- (sub$start + sub$end) / 2 / 1e6
  if (!is.null(from)) sub <- sub[sub$end / 1e6 > from, ]
  if (!is.null(to))   sub <- sub[sub$start / 1e6 < to, ]
  if (nrow(sub) == 0) stop("No windows in the requested region")

  p <- ggplot(sub, aes(x = mid, y = depth))

  hl <- highlights[highlights$chrom == chrom, ]
  if (nrow(hl) > 0) {
    p <- p + geom_rect(data = hl, inherit.aes = FALSE,
                       aes(xmin = start / 1e6, xmax = end / 1e6,
                           ymin = -Inf, ymax = Inf),
                       fill = "seagreen", alpha = 0.15)
  }

  p <- p +
    geom_point(size = 0.6, alpha = 0.5, colour = "grey30") +
    geom_hline(yintercept = auto_med, colour = "firebrick", linewidth = 0.7) +
    geom_hline(yintercept = auto_med / 2, colour = "firebrick",
               linetype = "dashed", linewidth = 0.5)

  if (smooth > 1 && nrow(sub) >= smooth) {
    k <- if (smooth %% 2 == 0) smooth + 1 else smooth
    sub$smoothed <- runmed(sub$depth, k = k, endrule = "median")
    p <- p + geom_line(data = sub, aes(y = smoothed),
                       colour = "steelblue", linewidth = 0.7)
  }

  region <- if (is.null(from) && is.null(to)) "whole chromosome" else
    sprintf("%.2f-%.2f Mb", ifelse(is.null(from), 0, from),
            ifelse(is.null(to), max(sub$end) / 1e6, to))

  p <- p +
    labs(title = sprintf("%s depth (%s)", chrom, region),
         subtitle = sprintf(
           "Solid: autosomal median (%.1f)   Dashed: half median (%.1f)",
           auto_med, auto_med / 2),
         x = "Position (Mb)", y = "Mean depth per 20 kb window") +
    theme_bw()

  if (!is.null(y_cap)) p <- p + coord_cartesian(ylim = c(0, y_cap * auto_med))
  p
}

# ---- Summarise a region relative to the autosomal median --------------------
# from, to in Mb. Returns the median depth and its ratio to the autosomes.
region_depth <- function(chrom, from, to) {
  sub <- d[d$chrom == chrom & d$start / 1e6 >= from & d$end / 1e6 <= to &
           d$depth > 0, ]
  med <- median(sub$depth)
  cat(sprintf("%s %.2f-%.2f Mb: %d windows, median depth %.1f (%.2f x autosomal)\n",
              chrom, from, to, nrow(sub), med, med / auto_med))
  invisible(med)
}

# ---- Whole-chromosome plots -------------------------------------------------
p_x <- plot_depth(chr_x, smooth = 25)
p_y <- plot_depth(chr_y, smooth = 25)
print(p_x)
print(p_y)

# ---- Zoomed plots (edit the coordinates, in Mb) -----------------------------
p_y_zoom <- plot_depth(chr_y, from = 0, to = 3)
p_x_zoom <- plot_depth(chr_x, from = 0, to = 3)
print(p_y_zoom)
print(p_x_zoom)

# ---- Region summaries for the PAR question ----------------------------------
region_depth(chr_y, 0,    0.39)   # placed scaffold
region_depth(chr_y, 0.39, 1.925)  # PAR aligned to the X
region_depth(chr_y, 3.25, 6.25)   # X-degenerate
region_depth(chr_x, 0,    0.265)  # X before the PAR alignment starts
region_depth(chr_x, 0.265, 1.81)  # X PAR aligned to the Y
region_depth(chr_x, 10,   140)    # X-specific

# ---- Save everything to one PDF ---------------------------------------------
pdf(out_pdf, width = 11, height = 4.5)
print(p_x); print(p_y); print(p_y_zoom); print(p_x_zoom)
dev.off()
cat("Plots saved to", out_pdf, "\n")
