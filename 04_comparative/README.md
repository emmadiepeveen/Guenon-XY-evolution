# 04_comparative

Comparisons of the guenon sex chromosomes with the great apes, siamang and macaque: synteny and alignability, orthologous Y genes, and selection on single-copy genes.

```
04_comparative/
├── 01_synteny_alignability/
│   ├── mash_distances.sh
│   ├── guide_tree_branch_lengths.R
│   ├── remove_t2t_centromeres.py
│   ├── run_cactus.sh
│   ├── run_halsynteny.sh
│   ├── run_halcoverage.sh
│   ├── alignability_matrix.py
│   └── plot_synteny.R
├── 02_orthology/
│   ├── extract_Y_cds.sh
│   ├── run_orthofinder.sh
│   └── classify_copies.*
└── 03_selection/
    ├── 01_<name>.ipynb
    ├── 02_<name>.ipynb
    └── 03_<name>.ipynb
```

**Requires:** the curated soft-masked X and Y chromosomes (`01_curation`) and the reference genomes listed in the main README. `02_orthology` needs the final Y annotation (`02_Y_gene_annotation/results`).

Note that the CACTUS Y alignment from `01_synteny_alignability` is also the input for the CAT liftover in `02_Y_gene_annotation`, so run CACTUS first.

---

## 01_synteny_alignability/

Whole-chromosome alignments of the X (16 species) and Y (13 species) with CACTUS.

| Step | File | What it does | Output |
|------|------|--------------|--------|
| 1 | `mash_distances.sh` | Mash sketch and pairwise distances between all X chromosomes. | `all_chrX_distances.txt` |
| 2 | `guide_tree_branch_lengths.R` | Scales the branch lengths of the species tree to substitutions per site using the Mash distances. | `data/trees/species_tree.nwk` |
| 3 | `remove_t2t_centromeres.py` | Removes the centromeres from the T2T X and Y assemblies (apes, siamang, macaque), for the alignability analysis. | `{Species}.noCen.fa` |
| 4 | `run_cactus.sh` | CACTUS alignments of the X and Y, with and without centromeres (seqfiles in `data/cactus_seqfiles/`). | `.hal` files |
| 5 | `run_halsynteny.sh` | halSynteny between neighbouring species in the phylogeny (`--minBlockSize 10000`). | `{Query}_vs_{Target}.psl` |
| 6 | `run_halcoverage.sh` | halCoverage of every species against every other species, on the alignments without centromeres. | `{Species}.cov` |
| 7 | `alignability_matrix.py` | Combines the halCoverage output into one matrix of alignability (% of the reference covered by the query). | `coverage_matrix_noCen_{X,Y}.csv` |
| 8 | `plot_synteny.R` | Plots the synteny blocks with SyntenyPlotteR. | figures below |

**Figures made by `plot_synteny.R`**

- Synteny of the X chromosome across all 16 species → **Figure 2**
- Synteny of the Y chromosome across all 13 species → **Figure 2**

`guide_tree_branch_lengths.R` also plots the species tree, for checking only.

---

## 02_orthology/

| File | What it does |
|------|--------------|
| `extract_Y_cds.sh` | Extracts the Y-linked coding sequences (longest isoform) from the annotation of every species. |
| `run_orthofinder.sh` | Groups the sequences into orthogroups with OrthoFinder. |
| `classify_copies.*` | Scores each orthogroup as present or absent per species, adds the guenon ampliconic copies (from `02_Y_gene_annotation/results/ampliconic_copies_filtered.tsv`), classifies species with several copies as ampliconic (≥97% protein identity) or multi-copy, marks PAR genes, and names each orthogroup. |

**Output:** the orthogroup table (**Supplementary Table 8**), which is plotted with `02_Y_gene_annotation/plot_orthology_heatmap.R`.

---

## 03_selection/

dN/dS analyses of single-copy Y genes (present in ≥3 species per clade, split into PAR and male-specific region) and 50 random single-copy X genes as a control, in apes and Cercopithecinae.

| File | What it does |
|------|--------------|
| `01_<name>.ipynb` | <selects the orthogroups and makes codon alignments with MACSE> |
| `02_<name>.ipynb` | <removes gapped codons, prunes the species tree and runs PAML codeml (M0 and branch models)> |
| `03_<name>.ipynb` | <compares the clades: Wilcoxon signed-rank test on M0 dN/dS, likelihood-ratio tests for the branch models> |

