# Guenon-XY-evolution

Scripts and notebooks for the manuscript:

> **Structural stability of Old World Monkey Y chromosomes contrasts with rapid Y rearrangement in apes**
> <Authors> (2026). *<Journal>*. DOI: <doi>

This repository contains the code used to curate the X and Y chromosomes of five male and three female guenon genome assemblies, annotate the guenon Y chromosomes (genes and sequence classes), and compare guenon and ape sex chromosomes (synteny, orthology, ampliconic gene families and selection).

---

## Contents

- [Species](#species)
- [Repository structure](#repository-structure)
- [Workflow](#workflow)
  - [1. Curation of the X and Y chromosomes](#1-curation-of-the-x-and-y-chromosomes)
  - [2. Y gene annotation](#2-y-gene-annotation)
  - [3. Y sequence classes](#3-y-sequence-classes)
  - [4. Comparative analyses](#4-comparative-analyses)
- [Data availability](#data-availability)
- [Software](#software)
- [Citation](#citation)

---

## Species

The guenon assemblies are from Jensen et al. (2026). Species codes are used in all file names.

| Code | Species | Sex | Sex chromosomes |
|------|---------|-----|-----------------|
| ANI | *Allenopithecus nigroviridis* | male | X, Y |
| ASO | *Allochrocebus solatus* | male | X, Y |
| EPA | *Erythrocebus patas* | male | X, Y |
| CCE | *Cercopithecus cephus* | male | X, Y |
| CPO | *Cercopithecus pogonias* | male | X, Y |
| ALH | *Allochrocebus lhoesti* | female | X (hap1, hap2) |
| CHA | *Cercopithecus hamlyni* | female | X (hap1, hap2) |
| CRO | *Cercopithecus roloway* | female | X (hap1, hap2) |

Comparison species (T2T assemblies, NCBI):

| Code | Species | Accession |
|------|---------|-----------|
| HomSap | *Homo sapiens* | GCF_009914755.1 |
| PanPan | *Pan paniscus* | GCF_029289425.2 |
| PanTro | *Pan troglodytes* | GCF_028858775.2 |
| GorGor | *Gorilla gorilla gorilla* | GCF_029281585.2 |
| PonPyg | *Pongo pygmaeus* | GCF_028885625.2 |
| PonAbe | *Pongo abelii* | GCF_028885655.2 |
| SymSyn | *Symphalangus syndactylus* | GCF_028878055.3 |
| MacFas | *Macaca fascicularis* | GCF_037993035.2 |
| CalJac | *Callithrix jacchus* (outgroup, gene searches and gene trees only) | GCF_049354715.1 |

In the comparative analyses, "OWM" is the five male guenons plus *M. fascicularis*, and "apes" the great apes plus the siamang.

---

## Repository structure

Every folder has its own README with the run order, what each file does and which figures and tables it makes.

```
Guenon-XY-evolution/
├── README.md
├── LICENSE
├── envs/                                     # conda environments and containers
│
├── data/                                     # small input files (large data: see Data availability)
│   ├── curated_assemblies/                   # final AGP files of the curated X and Y chromosomes
│   ├── cactus_seqfiles/                      # CACTUS seqfiles of the X and Y alignments
│   └── trees/                                # CACTUS guide trees (newick)
│
├── 01_curation/
│   ├── 01_read_depth/
│   │   ├── map_hifi_to_own_assembly.sh       # pbmm2 + mosdepth, HiFi reads vs own assembly
│   │   ├── map_hifi_to_macaque.sh            # pbmm2 + mosdepth, HiFi reads vs M. fascicularis
│   │   └── plot_depth.R                      # normalised depth plots
│   ├── 02_scaffold_search/
│   │   └── scaffold_search_pipeline.ipynb    # BLASTN search for unplaced X, Y and PAR scaffolds
│   ├── 03_scaffold_placement/
│   │   ├── hic_mapping.sh                    # bwa mem + samtools
│   │   ├── extract_pretext_maps.sh           # PretextMap of the sex chromosomes and scaffolds
│   │   └── find_bridging_hifi_reads.sh       # HiFi reads linking scaffolds to the X or Y
│   └── repeatmasker.sh                       # soft- and hard-masking; repeat annotation of the full assemblies
│
├── 02_Y_gene_annotation/
│   ├── 01_cat_liftover/
│   │   ├── run_cat.sh                        # CAT liftover from M. fascicularis (X and Y)
│   │   ├── orf_status_pseudogenes.ipynb      # ORF check of the lifted-over Y genes
│   │   └── absent_genes_read_coverage.R      # read depth at genes that did not lift over
│   ├── 02_ampliconic_genes/
│   │   ├── ampliconic_gene_detection.ipynb   # BLAT rounds 1-4, miniprot, filtering, gene trees
│   │   ├── family_loci_y.csv                 # macaque loci per ampliconic gene family
│   │   └── apes_y_ampliconic_genes.tsv       # ape and macaque copies for the gene trees
│   ├── 03_ab_initio/
│   │   ├── run_tiberius.sh                   # Tiberius gene prediction
│   │   ├── run_augustus.sh                   # AUGUSTUS gene prediction
│   │   └── ab_initio_validation.ipynb        # comparison with CAT, Swiss-Prot BLAST, filtering
│   ├── 04_final_annotation/
│   │   └── merge_annotations.py              # CAT + ampliconic copies + novel genes -> one GFF3
│   ├── plot_orthology_heatmap.R              # orthologous gene figure
│   └── results/
│       └── guenon_chrY_annotation.gff3       # final Y gene annotation of the five male guenons
│
├── 03_Y_sequence_classes/
│   ├── minimap2_X_vs_Y.sh                    # X-Y alignments for the PAR
│   ├── par_heterozygosity.sh                 # read depth + heterozygous SNPs in the PAR
│   ├── ampliconic_sequence_detection_winnowmap.sh
│   ├── lastz_self_alignment.sh               # self-alignments for palindromes
│   ├── run_biser.sh                          # segmental duplications
│   ├── seq_class_annotation.ipynb            # sequence classes, telomeres, segmental duplications
│   ├── plot_Y_sequence_classes.R             # sequence class figure
│   └── results/
│       ├── Y_sequence_classes.tsv            # final class of every position of each Y
│       ├── Y_palindromes.tsv
│       ├── Y_genes.tsv
│       ├── Y_segmental_duplications.tsv
│       ├── segmental_duplications_XY.tsv
│       └── telomere_status.tsv
│
└── 04_comparative/
    ├── 01_synteny_alignability/
    │   ├── run_cactus.sh                     # Mash distances, CACTUS, halSynteny
    │   ├── guide_tree_branch_lengths.R       # CACTUS guide trees
    │   ├── run_halcoverage.sh                # alignability matrix
    │   └── plot_synteny.R                    # synteny figures
    ├── 02_orthology/
    │   └── orthogroup_table.ipynb            # proteins, OrthoFinder, orthogroup table
    └── 03_selection/
        ├── 01_Y_genes_and_alignments.ipynb   # Y genes per clade and region, MACSE
        ├── 02_X_genes_and_alignments.ipynb   # 50 random X control genes, MACSE
        ├── 03_codeml_M0.ipynb                # dN/dS per gene and clade, Wilcoxon tests
        └── 04_branch_test.ipynb              # branch models on the 13-species tree
```

Scripts were run on a SLURM cluster. Paths are set at the top of each script or in the first cell of each notebook and need to be changed before running.

---

## Workflow

The folders follow the order of the Methods section of the manuscript, with one exception: the CAT liftover in `02_Y_gene_annotation` uses the CACTUS alignments, so run `04_comparative/01_synteny_alignability/run_cactus.sh` (Mash and CACTUS steps) after the curation and before the gene annotation.

### 1. Curation of the X and Y chromosomes

**Read depth** (`01_curation/01_read_depth/`). HiFi reads were mapped to each species' own assembly and to the *M. fascicularis* T2T genome with pbmm2, and depth was calculated in 20 kb windows with mosdepth. `plot_depth.R` normalises depth by the median autosomal depth and plots it along the X and Y.

**Scaffold search** (`01_curation/02_scaffold_search/`). `scaffold_search_pipeline.ipynb` searches *M. fascicularis* X-linked ampliconic genes, Y-linked ampliconic genes and PAR genes against the guenon sex chromosomes and all unplaced scaffolds with BLASTN (≥90% identity, e-value ≤1e-5).

**Scaffold placement** (`01_curation/03_scaffold_placement/`). Hi-C reads were mapped with bwa mem and contact maps of the sex chromosomes and scaffolds of interest were made with PretextMap. Scaffolds were placed manually in PretextViewAI, guided by HiFi reads bridging a scaffold and the X or Y, with the X and Y curated together. The curated maps were converted back to FASTA with `pretext-to-asm` from agptf:

```bash
pretext-to-asm \
    -a {Species}_reference_with_scaffolds.fasta \
    -p {Species}_Y_scaffolds_PAR_focused_X_Y_v3.pretext.agp_1 \
    -o {SP}_chrY_v3.fasta
```

The final AGP files are in `data/curated_assemblies/`.

**Repeat masking** (`01_curation/repeatmasker.sh`). RepeatMasker (primate library) masks the curated X and Y chromosomes soft (`-xsmall`; input for gene prediction, CACTUS and the satellite density) and hard (input for the ampliconic, palindrome and X-degenerate analyses). A second mode annotates the repeats of the full haplotype 1 assemblies, for the satellite filter of the segmental duplications.

### 2. Y gene annotation

1. **Liftover** (`01_cat_liftover/`): the *M. fascicularis* annotation is lifted over to the guenons with CAT (transMap) via the CACTUS alignments, for the Y (5 male guenons) and the X (8 guenons). Lifted-over Y genes are checked for intact ORFs (Supplementary Table 2), and macaque genes that did not lift over are checked for read coverage.
2. **Ampliconic genes** (`02_ampliconic_genes/`): `ampliconic_gene_detection.ipynb` finds copies of CDY, DAZ, HSFY, RBMY and TSPY with four rounds of BLAT, builds a gene model per copy with miniprot, keeps copies with ≥95% coverage and a family-specific identity, and builds the gene trees (MACSE + IQ-TREE, rooted on *C. jacchus*).
3. **Ab initio prediction** (`03_ab_initio/`): Tiberius and AUGUSTUS are run on each Y. `ab_initio_validation.ipynb` keeps Tiberius genes not lifted over by CAT, searches them against Swiss-Prot with blastp, removes transposable-element hits and repeat-rich or fragmentary predictions, uses AUGUSTUS as independent support, and checks the genes against the macaque Y and the guenon X (PAR duplications, Supplementary Table 4).
4. **Final annotation** (`04_final_annotation/`): `merge_annotations.py` combines the CAT genes, the ampliconic copies and the novel genes of all five species into `results/guenon_chrY_annotation.gff3`.

`plot_orthology_heatmap.R` makes the orthologous gene figure from the orthogroup table of `04_comparative/02_orthology`.

### 3. Y sequence classes

All scripts are in `03_Y_sequence_classes/`; see the README in that folder for the run order and the tidk command for the telomeres. The shell scripts make the alignments, and `seq_class_annotation.ipynb` calls the PAR, satellite, ampliconic, palindromic, X-degenerate and X-transposed regions, integrates them into one class per position, classifies the telomeres of all sex chromosome ends and summarises the segmental duplications. `plot_Y_sequence_classes.R` makes the sequence class figure, using the classes of Zhang et al. (2025) for *M. fascicularis*.

### 4. Comparative analyses

- **Synteny and alignability** (`01_synteny_alignability/`): Mash distances scale the branch lengths of the CACTUS guide trees; CACTUS alignments of the X (16 species) and Y (13 species); halSynteny blocks between species that are neighbours in the phylogeny, plotted with `plot_synteny.R`; and alignability with halCoverage.
- **Orthology** (`02_orthology/`): one protein per gene (longest isoform) of every Y annotation, OrthoFinder, and an orthogroup table with the copy number per species, ampliconic (≥97% protein identity) or multi-copy status, and PAR location. With a gene name column and marks for mapping, gene prediction and pseudogenes added by hand, this table is Supplementary Table 8.
- **Selection** (`03_selection/`): dN/dS of single-copy Y genes (PAR and MSY) and 50 random single-copy X genes in apes and OWM with codeml M0, compared between clades with Wilcoxon signed-rank tests, and branch models (ω_stem, ω_apes, ω_OWM) on the 13-species tree with likelihood-ratio tests.

---

## Data availability

- Guenon genome assemblies and raw PacBio HiFi and Hi-C data: Jensen et al. (2026), [DOI](https://doi.org/10.64898/2026.09.14.751345)
- Curated guenon X and Y chromosomes: <Zenodo DOI / accession>
- Final Y gene annotation: `02_Y_gene_annotation/results/guenon_chrY_annotation.gff3`
- Reference genomes: NCBI accessions listed under [Species](#species)
- Ape PAR coordinates and sequence classes: supplementary files of Makova et al. (2024); *M. fascicularis* Y sequence classes: Zhang et al. (2025)

---

## Software

| Tool | Version | Used for |
|------|---------|----------|
| pbmm2 | 1.13.0 | HiFi read mapping |
| mosdepth | 0.3.3 | read depth |
| BLAST+ | 2.14.1 | scaffold search, protein searches |
| bwa | 0.7.19-r1273 | Hi-C mapping |
| samtools | 1.21 | BAM processing |
| PretextMap / PretextViewAI | 0.2.4 / 1.0.5 | Hi-C contact maps, manual curation |
| agptf | <version> | AGP to FASTA |
| RepeatMasker | 4.1.5 | repeat masking |
| CACTUS (incl. halSynteny, halCoverage, Mash) | 2.9.0 | whole-chromosome alignments, synteny, alignability |
| CAT | <version> | annotation liftover |
| BLAT | 35 | ampliconic gene copies |
| miniprot | 0.18-r281 | ampliconic gene models |
| Tiberius | 2.0.0 | ab initio gene prediction |
| AUGUSTUS | 3.5.0 | ab initio gene prediction |
| gffread | 0.12.7 | CDS / protein extraction |
| gffcompare | 0.12.10 | comparison with CAT |
| BEDTools | 2.31.1 | interval operations |
| minimap2 | 2.30-r1287 | X-Y alignments |
| bcftools | 1.20 | heterozygous SNPs |
| Meryl | r977 | repetitive k-mers |
| Winnowmap2 | 2.03 | ampliconic regions |
| LASTZ | 1.04.52 | self-alignments |
| Palindrover | 0.1.5 | palindromes |
| MashMap | 3.1.3 | X-degenerate regions |
| BISER | 1.4 | segmental duplications |
| tidk | 0.2.65 | telomeres |
| OrthoFinder | 3.1.5 | orthologous genes |
| MACSE | 2.07 | codon alignments |
| IQ-TREE | 3.1.1 | gene trees |
| PAML (codeml) | 4.10.10 | selection analyses |
| SyntenyPlotteR | 1.0.0 | synteny plots (adapted `draw.linear`) |

Conda environments are in `envs/`.

---

## Citation

If you use this code, please cite:

> FILL IN <

## Contact

Emma Diepeveen - emdi@birc.au.dk
