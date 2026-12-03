# Read depth of each guenon at the macaque genes that did not lift over ("Absent"),
# using the HiFi depth on the macaque genome (01_curation/01_read_depth/map_hifi_to_macaque.sh).
# Depth is normalised by the median autosomal depth of the species. A gene with
# norm_depth above MIN_NORM_DEPTH has reads mapping to it, so it may be unassembled
# rather than truly absent.

library(tidyverse)

DEPTH_DIR      <- "~/Downloads/guenon_seq_depth_macaque"
PRESENCE_TSV   <- "~/Downloads/macfas_genes_vs_guenons_presence.tsv"
MIN_NORM_DEPTH <- 0.1

species_map <- c(ANI = "Allenopithecus_nigroviridis", ASO = "Allochrocebus_solatus",
                 EPA = "Erythrocebus_patas", CPO = "Cercopithecus_pogonias",
                 CCE = "Cercopithecus_cephus")

absent_genes <- read_tsv(PRESENCE_TSV, show_col_types = FALSE) %>%
  select(Gene, seqid, start, end, all_of(names(species_map))) %>%
  pivot_longer(all_of(names(species_map)), names_to = "species_code", values_to = "status") %>%
  filter(status == "Absent") %>%
  mutate(species = species_map[species_code]) %>%
  select(-status)

depth_at_genes <- function(genes) {
  d <- read_tsv(file.path(DEPTH_DIR, paste0(unique(genes$species), "_window20000.regions.bed.gz")),
                col_names = c("chr", "start", "end", "depth"), show_col_types = FALSE)
  median_auto <- d %>% filter(!chr %in% genes$seqid) %>% pull(depth) %>% median()

  # mean depth of the 20 kb windows overlapping each gene
  per_gene <- pmap_dfr(list(genes$seqid, genes$start, genes$end), function(chrom, s, e) {
    hits <- d %>% filter(chr == chrom, end > s, start < e)
    tibble(n_windows = nrow(hits), mean_depth = mean(hits$depth))
  })
  bind_cols(genes, per_gene) %>% mutate(norm_depth = mean_depth / median_auto)
}

depth_at_absent <- absent_genes %>%
  group_split(species) %>%
  map_dfr(depth_at_genes) %>%
  mutate(has_read_support = norm_depth > MIN_NORM_DEPTH) %>%
  arrange(desc(norm_depth))

write_tsv(depth_at_absent, file.path(dirname(PRESENCE_TSV), "depth_at_absent_genes.tsv"))
