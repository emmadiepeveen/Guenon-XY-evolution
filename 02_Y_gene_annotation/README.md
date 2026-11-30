# 02_Y_gene_annotation

Gene annotation of the Y chromosomes of the five male guenons: liftover from *M. fascicularis*, detection of ampliconic gene copies, ab initio prediction of genes not annotated by the liftover, and the final combined annotation.

```
02_Y_gene_annotation/
├── 01_cat_liftover/
│   ├── reformat_macfas_gff.py
│   ├── run_cat.sh
│   ├── orf_status_pseudogenes.*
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
│   └── merge_annotations.*
├── plot_orthology_heatmap.R
└── results/
    ├── {Species}_chrY_annotation.gff3
    ├── ampliconic_copies_filtered.tsv
    └── gene_trees/
```

**Requires:** the curated, soft-masked Y chromosomes (`01_curation`) and the CACTUS Y alignment (`04_comparative/01_synteny_alignability`).

Run order: 01 → 02 → 03 → 04. `plot_orthology_heatmap.R` is run after the orthology analysis in `04_comparative/02_orthology`.

---

## 01_cat_liftover/

| File | What it does | Output |
|------|--------------|--------|
| `reformat_macfas_gff.py` | Adds the attributes CAT needs (gene_biotype, transcript_biotype, transcript_id, transcript_name, gene_id, gene_name) to every transcript and pseudogene, using the information of the parent gene, and removes `cDNA_match` and `region` lines. | CAT-ready macaque GFF3 |
| `run_cat.sh` | Lifts the macaque annotation over to the guenons with CAT (transMap only), using the CACTUS alignment. Run once for the Y (5 male guenons) and once for the X (all 8 guenons). | `consensus_gene_set/{Species}.gff3` |
| `orf_status_pseudogenes.*` | Flags lifted-over single-copy genes with missing start or stop codons, frameshifts, premature stops or truncation (<90% of the macaque CDS). Flagged genes were inspected manually in alignments with the macaque ortholog. | list of putative pseudogenes (**Supplementary Table 2**) |
| `absent_genes_read_coverage.R` | Finds regions on the macaque X and Y without any guenon read coverage (using the depth files from `01_curation/01_read_depth`), to confirm that genes that did not lift over are truly absent. | table of zero-coverage regions per species |

---

## 02_ampliconic_genes/

`ampliconic_gene_detection.ipynb` estimates the copy number of the five ampliconic gene families on the macaque Y (CDY, DAZ, HSFY, RBMY and TSPY) and builds their gene trees. The notebook has these parts:

1. **BLAT round 1:** spliced macaque CDS as query (≥85% identity, ≥40% coverage, ≥25% matched bases, block count ≤3× exon number, span ≤2× gene length).
2. **BLAT round 2:** genomic sequences of the round 1 hits as self-query, to find more diverged copies.
3. **BLAT round 3:** lower-identity self-query restricted to the known array region.
4. **BLAT round 4:** short (~200 bp) sequences from exon blocks of chimeric hits, to resolve dense tandem arrays.
5. **Summary tables:** copy number per family and species after each round, and a per-copy detail table.
6. **miniprot:** exon-resolved gene models per locus, using a family-specific flank (DAZ 80 kb, RBMY 30 kb, CDY 10 kb, HSFY 5 kb, TSPY 2 kb) and the macaque protein as query.
7. **Filtering:** copies are kept when miniprot covers ≥95% of the macaque protein with a family-specific identity (CDY 91%, DAZ 90%, HSFY 92%, RBMY 75%, TSPY 84%).
8. **Gene trees:** CDS of all copies in guenons, apes and macaque plus a *C. jacchus* outgroup, codon alignment with MACSE and trees with IQ-TREE (ModelFinder, 1000 ultrafast bootstraps).

**Input files in this folder**

- `family_loci_y.csv`: macaque gene loci per ampliconic family, used as BLAT queries.
- `apes_y_ampliconic_genes.tsv`: coordinates of the ape and macaque copies, used for the gene trees.

**Figures**

- Gene trees per family, rooted on *C. jacchus*, tips coloured by species (part 8) → **Figure 4** / **Supplementary Figure 4**

**Output:** `results/ampliconic_copies_filtered.tsv` and `results/gene_trees/`.

---

## 03_ab_initio/

Ab initio prediction to find protein-coding genes that the liftover could not annotate.

| File | What it does |
|------|--------------|
| `run_tiberius.sh` | Tiberius (`--model_cfg mammalia_softmasking_v2`) on each soft-masked Y. |
| `run_augustus.sh` | AUGUSTUS (`--species=human`) on each soft-masked Y. |
| `ab_initio_validation.ipynb` | Run once per species (set `SP` in the first cell). See below. |

`ab_initio_validation.ipynb`:

1. Compares the Tiberius predictions with the CAT annotation and keeps predictions that do not overlap a CAT gene on the same strand.
2. Translates them (gffread) and searches them against Swiss-Prot (blastp, e-value ≤1e-5).
3. Calculates the fraction of each CDS covered by repeats (bedtools, RepeatMasker `.out`).
4. Uses AUGUSTUS predictions at the same position and strand as independent support.
5. Removes the macaque ampliconic genes, transposable-element proteins, and predictions with >90% repeat overlap, <85% identity or <75% coverage of the best hit.
6. Combines all species and checks whether each gene is present on the macaque Y and on the guenon X.

**Output:** `{SP}_tiberius_novel_filtered.tsv` per species, used in `04_final_annotation`.

---

## 04_final_annotation/

`merge_annotations.*` combines the CAT liftover, the filtered ampliconic gene copies (miniprot models) and the novel ab initio genes into one GFF3 per species. Genes already in the macaque PAR (PLCXD1, GTPBP6, PPP2R3B, SHOX, AKAP17A, P2RY8, SLC25A6, ASMTL) are left out of the novel genes, and genes with several copies are numbered (e.g. KRT18_1, KRT18_2).

**Output:** `results/{Species}_chrY_annotation.gff3`.

---

## plot_orthology_heatmap.R

Makes the orthologous gene figure from the orthogroup table produced in `04_comparative/02_orthology` (**Supplementary Table 8**).

- **Panel A:** number of genes shared by 1 to 13 species
- **Panel B:** number of genes shared within Cercopithecinae and within apes
- **Panel C:** heatmap of gene presence and copy number status (single-copy, multi-copy, ampliconic) per species, with corner marks for PAR genes, X-degenerate genes and pseudogenes

Figure output → **Figure 2**

---

## results/

| File | Contents |
|------|----------|
| `{Species}_chrY_annotation.gff3` | final Y gene annotation per guenon species |
| `ampliconic_copies_filtered.tsv` | all ampliconic gene copies that passed the miniprot filter, with coordinates, identity and coverage |
| `gene_trees/` | IQ-TREE tree files (newick) per ampliconic gene family |
