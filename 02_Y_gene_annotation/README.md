# 02_Y_gene_annotation

Gene annotation of the Y chromosomes of the five male guenons: liftover from *M. fascicularis*, detection of ampliconic gene copies, ab initio prediction of genes of non-macaque genes, and the final combined annotation.

```
02_Y_gene_annotation/
├── 01_cat_liftover/
│   ├── run_cat.sh
│   ├── orf_status_pseudogenes.ipynb
│   └── absent_genes_read_coverage.R
├── 02_ampliconic_genes/
│   ├── ampliconic_gene_detection.ipynb
│   ├── family_loci_y.csv
│   └── apes_y_ampliconic_genes.tsv
├── 03_ab_initio/
│   ├── run_tiberius.sh
│   ├── run_augustus.sh
│   └── ab_initio_validation.ipynb
├── 04_final_annotation/
│   └── merge_annotations.py
├── plot_orthology_heatmap.R
└── results/
    └── guenon_chrY_annotation.gff3
```

**Requires:** the curated Y chromosomes and their soft-masked versions and RepeatMasker `.out` files (`01_curation`), the HiFi depth on the macaque genome (`01_curation/01_read_depth`), and the CACTUS X and Y alignments (`04_comparative/01_synteny_alignability`).

Run order: 01 → 02 → 03 → 04. `plot_orthology_heatmap.R` is run after the orthology analysis in `04_comparative/02_orthology`.

---

## 01_cat_liftover/

| File | What it does | Output |
|------|--------------|--------|
| `run_cat.sh` | Lifts the macaque annotation over to the guenons with CAT (transMap only), using the CACTUS alignment. The CAT config is written by the script. Usage: `sbatch run_cat.sh Y` (5 male guenons) or `sbatch run_cat.sh X` (all 8 guenons; used in `03_ab_initio` and the selection analyses). | `CAT_{x,y}_v3/output/consensus_gene_set/{Species}.gff3` |
| `orf_status_pseudogenes.ipynb` | Flags lifted-over single-copy Y genes with a missing start or stop codon, a frameshift, a premature stop or truncation (<90% of the macaque protein), and writes CDS and protein FASTAs per gene (macaque + guenons) for manual inspection. | `Y_gene_ORF_status.tsv` (**Supplementary Table 2**) |
| `absent_genes_read_coverage.R` | Normalised HiFi read depth (on the macaque genome) at the macaque genes that did not lift over, to confirm that they are truly absent (these are all also visually inspected using bam files). | `depth_at_absent_genes.tsv` |

No figures.

---

## 02_ampliconic_genes/

`ampliconic_gene_detection.ipynb` estimates the copy number of the five ampliconic gene families on the macaque Y (CDY, DAZ, HSFY, RBMY, TSPY) and builds their gene trees:

1. **BLAT rounds 1-4:** macaque CDS as query (≥85% identity, ≥40% coverage, ≥25% matched bases, block count ≤3× exon number, span ≤2× gene length), then self-queries of the copies found (round 2), a lower-identity self-query restricted to the array region (round 3), and short exon-block clusters from chimeric hits (round 4).
2. **Copy number tables:** copies per family and species after each round, and a per-copy table.
3. **miniprot:** gene model per copy, using a family-specific flank (DAZ 80 kb, RBMY 30 kb, CDY 10 kb, HSFY 5 kb, TSPY 2 kb) and the macaque proteins as query.
4. **Filtering:** copies are kept when miniprot covers ≥95% of the macaque protein with a family-specific identity (CDY 91%, DAZ 90%, HSFY 92%, RBMY 75%, TSPY 84%).
5. **Gene trees:** CDS of all copies in guenons, apes and macaque plus a *C. jacchus* outgroup, codon alignment with MACSE and trees with IQ-TREE (ModelFinder, 1000 ultrafast bootstraps), rooted on *C. jacchus*.

**Input files in this folder**

- `family_loci_y.csv`: macaque loci per ampliconic gene family.
- `apes_y_ampliconic_genes.tsv`: the ape and macaque copies of the five families, used for the gene trees.

**Figures**

- Gene trees per family, rooted on *C. jacchus*, tips coloured by species → **Figure 4** / **Supplementary Figure 4**

**Output:** `ampliconic_copies_filtered.tsv` (input for `04_final_annotation`), copy number tables and the gene trees.

---

## 03_ab_initio/

| File | What it does |
|------|--------------|
| `run_tiberius.sh` | Tiberius (`--model_cfg mammalia_softmasking_v2`) on each Y. |
| `run_augustus.sh` | AUGUSTUS (`--species=human --softmasking=1`) on each soft-masked Y. |
| `ab_initio_validation.ipynb` | Part A is run once per species (set `SP`), part B once for all species. |

`ab_initio_validation.ipynb`:

- **A1:** compares the Tiberius and AUGUSTUS predictions with the CAT annotation (gffcompare) and keeps Tiberius predictions without a same-strand overlap with a CAT gene.
- **A2:** translates them (gffread) and searches them against Swiss-Prot (blastp, e-value ≤1e-5).
- **A3:** calculates the fraction of each CDS covered by repeats (bedtools, RepeatMasker `.out`).
- **A4:** marks AUGUSTUS support (a prediction not in CAT at the same position and strand), and removes ampliconic genes, transposable-element proteins, and predictions with >90% repeat overlap, <85% identity or <75% coverage of the best hit.
- **B1:** combines all species and checks whether each gene is on the macaque Y.
- **B2:** for the genes on the macaque Y, checks where they are annotated on the CAT X and Y of the same species (used for the PAR duplications, **Supplementary Table 4**).

**Output:** `{SP}_tiberius_novel_filtered.tsv` per species, `all_species_tiberius_novel_filtered.tsv`, `ab_initio_genes_guenons.tsv` and `PAR_candidates_X_check.tsv`.

---

## 04_final_annotation/

`merge_annotations.py` combines, for all five species, into one GFF3:

1. the CAT liftover, without the ampliconic loci (these did not lift over reliably);
2. the filtered ampliconic gene copies: per copy the miniprot model with the highest identity, in chromosome coordinates;
3. the novel ab initio genes, except genes already in the macaque PAR (PLCXD1, GTPBP6, PPP2R3B, SHOX, AKAP17A, P2RY8, SLC25A6, ASMTL). Genes with several copies in a species are numbered (e.g. KRT18_1, KRT18_2).

All IDs start with the species code, so they are unique across species.

**Output:** `results/guenon_chrY_annotation.gff3`.

---

## plot_orthology_heatmap.R

Makes the orthologous gene figure from the orthogroup table produced in `04_comparative/02_orthology` (**Supplementary Table 8**).

- **Panel A:** number of genes shared by 1 to 13 species
- **Panel B:** number of genes shared within Cercopithecinae and within apes
- **Panel C:** heatmap of gene presence and copy number status (single-copy, multi-copy, ampliconic) per species, with corner marks for PAR genes, X-degenerate genes and pseudogenes

→ **Figure 2**

---

## results/

| File | Contents |
|------|----------|
| `guenon_chrY_annotation.gff3` | final Y gene annotation of the five male guenons (seqids ANIY, ASOY, CCEY, CPOY, EPAY) |

