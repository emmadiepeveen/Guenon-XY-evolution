# 04_comparative

Comparisons of the guenon sex chromosomes with the great apes, siamang and macaque: synteny and alignability, orthologous Y genes, and selection on single-copy genes.

```
04_comparative/
├── 01_synteny_alignability/
│   ├── run_cactus.sh
│   ├── guide_tree_branch_lengths.R
│   ├── run_halcoverage.sh
│   └── plot_synteny.R
├── 02_orthology/
│   └── orthogroup_table.ipynb
└── 03_selection/
    ├── 01_Y_genes_and_alignments.ipynb
    ├── 02_X_genes_and_alignments.ipynb
    ├── 03_codeml_M0.ipynb
    └── 04_branch_test.ipynb
```

**Requires:** the curated soft-masked X and Y chromosomes (`01_curation`) and the reference genomes listed in the main README. `02_orthology` needs the Y gene annotations of all species (`02_Y_gene_annotation`) and the ape PAR coordinates of Makova et al. (2024).

Run `01_synteny_alignability` (CACTUS) before `02_Y_gene_annotation`: the CAT liftover uses the CACTUS alignments.

---

## 01_synteny_alignability/

Whole-chromosome alignments of the X (16 species) and Y (13 species) with CACTUS v2.9.0, synteny between neighbouring species, and alignability.

| Step | File | What it does | Output |
|------|------|--------------|--------|
| 1 | `run_cactus.sh mash` | Mash sketch and pairwise distances between all X chromosomes. | `all_chrX_distances.txt` |
| 2 | `guide_tree_branch_lengths.R` | Scales the branch lengths of the species tree (Mya) to substitutions per site with the mean Mash distance; the Y tree is the same without the female species. These trees go into the CACTUS seqfiles. | `species_tree_{X,Y}.nwk` |
| 3 | `run_cactus.sh cactus X` / `Y` | CACTUS alignment of the X and Y (seqfiles in `data/cactus_seqfiles/`). | `Final_All_chr{X,Y}_alignment_v3.hal` |
| 4 | `run_cactus.sh synteny X` / `Y` | halSynteny between species that are neighbours in the phylogeny (`--minBlockSize 10000`); run as an array, `--array=0-14` for the X and `--array=0-11` for the Y. | `{Query}_vs_{Target}_{x,y}_v3.psl` |
| 5 | `run_halcoverage.sh X` / `Y` | halCoverage with every species as reference, combined into a matrix of alignability (% of the reference covered by the query). | `coverage_matrix_{X,Y}.csv` |
| 6 | `plot_synteny.R` | Synteny blocks ≥10 kb as ribbons between the chromosomes (same orientation / inverted). | figures below |

The CACTUS Y alignment is also the input for the CAT liftover in `02_Y_gene_annotation`, and the X alignment for the CAT liftover of the X.

**Figures made by `plot_synteny.R`**

- Synteny of the X chromosome across all 16 species → **Figure 3a**
- Synteny of the Y chromosome across all 13 species → **Figure 3d**

`guide_tree_branch_lengths.R` also plots the guide tree, for checking only.

---

## 02_orthology/

`orthogroup_table.ipynb`:

1. **Proteins:** one protein per gene (longest isoform, gffread) from the Y annotation of every species, with IDs `SPECIES__geneid`; the chosen transcripts are saved in `maps/gene_isoform_map.tsv`, so that `03_selection` uses the matching CDS.
2. **OrthoFinder:** run on the command line (command in the notebook).
3. **Orthogroup table:** one row per orthogroup (including genes found in one species only) with the copy number per species. Species with several copies are marked ampliconic `(AM)` (at least one pair of copies ≥97% protein identity) or multi-copy `(MC)`, except for the five ampliconic families, and copies in the PAR are marked `(PAR)` / `(PAR2)`.

PAR coordinates: guenons from `03_Y_sequence_classes/results/Y_sequence_classes.tsv`, macaque from Zhang et al. (2025), apes and siamang from the supplementary files of Makova et al. (2024) (`regions_masked_chrY.csv` and `AdditionalFile2-SeqClasses.tsv`, not included here; set their paths at the top of the notebook).

The guenon proteins were extracted from the per-species versions of the final Y annotation, before the five species were combined into one GFF with species-prefixed IDs.

**Output:** `orthogroup_table_final.tsv` / `.xlsx`.

The heatmap input (**Supplementary Table 8**, plotted with `02_Y_gene_annotation/plot_orthology_heatmap.R`) is this table with two manual additions: a `Gene_name` column (the most common gene name of the orthogroup, or an abbreviation of its description) and the marks `*` (identified by mapping, not liftover), `^` (identified by ab initio gene prediction) and `$` (putatively pseudogenised).

used to make figure 2
---

## 03_selection/

dN/dS of single-copy Y genes (single-copy in ≥3 species per clade, PAR and MSY separately) and of 50 random single-copy X genes outside the PAR (control), in apes (great apes + siamang) and OWM (five guenons + macaque). Run the notebooks in order.

| File | What it does |
|------|--------------|
| `01_Y_genes_and_alignments.ipynb` | From the orthogroup table (`02_orthology`): removes the ampliconic families, decides per clade whether a gene is tested and in which region, extracts the CDS of the same isoform as in OrthoFinder, and makes codon alignments with MACSE per gene and clade. |
| `02_X_genes_and_alignments.ipynb` | The same for the X: one protein per gene, OrthoFinder (command in the notebook), orthogroups single-copy in all 13 species outside the PAR, CDS check, a random sample of 50 genes intact in all species (seed 42), MACSE alignments. |
| `03_codeml_M0.ipynb` | Per gene and clade: removes codons with gaps, frameshifts, `N` or stops in any species, prunes the clade tree, runs codeml M0; then median and IQR of ω per clade and region, and the Wilcoxon signed-rank test of apes vs OWM on the genes tested in both. |
| `04_branch_test.ipynb` | Concatenated alignments of all genes with all 13 species (Y PAR, Y MSY, X, autosomes); codeml M0 and branch models (ω_stem, ω_apes, ω_OWM vs ω_apes = ω_OWM) with likelihood-ratio tests. |



