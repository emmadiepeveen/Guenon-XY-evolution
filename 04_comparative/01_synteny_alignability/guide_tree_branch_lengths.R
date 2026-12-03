# Guide tree for CACTUS: the species tree (divergence times in Mya) with its branch lengths
# scaled to substitutions per site, using the mean pairwise Mash distance between the X chromosomes
# (run_cactus.sh mash). The tip names match the FASTA names in the CACTUS seqfiles.

library(ape)
library(tidyverse)

dist_df <- read_tsv("all_chrX_distances.txt", col_names = c("seq1", "seq2", "dist", "pval", "hashes")) %>%
  mutate(across(c(seq1, seq2), ~ str_remove(basename(.x), "\\.fasta.*")))

tree <- read.tree(text = paste0(
  "((((((Pan_troglodytes:2.24,Pan_paniscus:2.24):4.54,Homo_sapiens:6.79):2.46,Gorilla_gorilla:9.25):8.33,",
  "(Pongo_pygmaeus:2.91,Pongo_abelii:2.91):14.66):2.92,Symphalangus_syndactylus:20.49):8.93,",
  "((Macaca_fascicularis:13.06,(((((Cercopithecus_cephus:6.12,Cercopithecus_roloway:6.12):0.13,",
  "Cercopithecus_pogonias:6.24):0.51,Cercopithecus_hamlyni:6.75):1.09,(Erythrocebus_patas:5.9,",
  "(Allochrocebus_lhoesti:2.57,Allochrocebus_solatus:2.57):3.33):1.94):2.55,Allenopithecus_nigroviridis:10.4):2.67):4.99,",
  "Rhinopithecus_roxellana:18.06):11.36);"))

tree$tip.label <- c(
  Pan_troglodytes = "PanTro_X", Pan_paniscus = "PanPan_X", Homo_sapiens = "HomSap_X",
  Gorilla_gorilla = "GorGor_X", Pongo_pygmaeus = "PonPyg_X", Pongo_abelii = "PonAbe_X",
  Symphalangus_syndactylus = "SymSyn_X", Macaca_fascicularis = "MacFas_chrX",
  Cercopithecus_cephus = "CCE_chrX", Cercopithecus_roloway = "CRO_chrX_hap1",
  Cercopithecus_pogonias = "CPO_chrX", Cercopithecus_hamlyni = "CHA_chrX_hap1",
  Erythrocebus_patas = "EPA_chrX", Allochrocebus_lhoesti = "ALH_chrX_hap1",
  Allochrocebus_solatus = "ASO_chrX", Allenopithecus_nigroviridis = "ANI_chrX",
  Rhinopithecus_roxellana = "RhiRox_chrX")[tree$tip.label]

# scale: mean Mash distance / mean branch length in Mya
mean_mash <- mean(dist_df$dist[dist_df$seq1 != dist_df$seq2])
tree$edge.length <- tree$edge.length * mean_mash / mean(tree$edge.length)

# X: all species. Y: without the female species (hap1 = female assemblies)
y_tree <- drop.tip(tree, c("CRO_chrX_hap1", "CHA_chrX_hap1", "ALH_chrX_hap1"))
cat("X guide tree:\n", write.tree(tree), "\n\nY guide tree:\n", write.tree(y_tree), "\n")
write.tree(tree, "species_tree_X.nwk")
write.tree(y_tree, "species_tree_Y.nwk")

plot(tree, font = 3, cex = 0.6, main = "Scaled guide tree (X)")    # for checking only
