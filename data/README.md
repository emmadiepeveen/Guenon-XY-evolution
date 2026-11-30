# data

Small input files used by the scripts in this repository.

```
data/
├── curated_assemblies/
│   ├── {SP}_chrX_v3.agp              # male species: ANI, ASO, CCE, CPO, EPA
│   ├── {SP}_chrY_v3.agp
│   ├── {SP}_chrX_hap1_v3.agp         # female species: ALH, CHA, CRO
│   └── {SP}_chrX_hap2_v3.agp
└── trees/
    └── species_tree.nwk              # species tree with branch lengths in substitutions
```

## curated_assemblies/

AGP files describing the final (v3) curated X and Y chromosomes: which contigs and unplaced scaffolds were joined, in which order and orientation. They were exported from PretextViewAI after manual curation (see [`01_curation`](../01_curation/README.md)). Together with the original assemblies of Jensen et al. (2026), they reproduce the curated chromosome FASTA files used in all downstream analyses.

## trees/

Species tree used as the CACTUS guide tree. The topology follows the published primate phylogeny, and the branch lengths were scaled to substitutions per site using Mash distances between the X chromosomes (made with `04_comparative/01_synteny_alignability/guide_tree_branch_lengths.R`). The same topology, pruned to the species present, is used for the selection analyses.
