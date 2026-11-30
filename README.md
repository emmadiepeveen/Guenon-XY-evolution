# Guenon-XY-evolution

Scripts and notebooks for the manuscript:

> **Structural stability of Old World Monkey Y chromosomes contrasts with rapid Y rearrangement in apes **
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
| CalJac | *Callithrix jacchus* (outgroup, gene searches only) | GCF_049354715.1 |

---

## Repository structure

```
guenon-sex-chromosomes/
├── README.md
├── LICENSE
├── envs/                                   # conda environments and containers
│
├── data/                                   # small input files (large data: see Data availability)
│   ├── curated_assemblies/                 # final AGP files of the curated X and Y chromosomes
│   ├── cactus_seqfiles/                    # CACTUS seqfiles (with and without centromeres)
│   ├── cat_configs/                        # CAT configuration files
│   └── trees/                              # species tree (newick)
│
├── 01_curation/
│   ├── 01_read_depth/
│   │   ├── map_hifi_to_own_assembly.sh     # pbmm2 + mosdepth, HiFi reads vs own assembly
│   │   ├── map_hifi_to_macaque.sh          # pbmm2 + mosdepth, HiFi reads vs M. fascicularis
│   │   └── plot_depth.R                    # normalised depth plots (Supplementary Figure 1)
│   ├── 02_scaffold_search/
│   │   └── scaffold_search_pipeline.ipynb  # BLASTN search for unplaced X/Y/PAR scaffolds
│   ├── 03_scaffold_placement/
│   │   ├── hic_mapping_pretextmap.sh       # bwa mem + samtools + PretextMap
│   │   └── find_bridging_hifi_reads.sh     # HiFi reads linking scaffolds to the X/Y
│   └── repeatmasker.sh                     # soft- and hard-masking of the curated X and Y
│
├── 02_Y_gene_annotation/
│   ├── 01_cat_liftover/
│   │   ├── reformat_macfas_gff.py          # make the macaque GFF3 CAT-compatible
│   │   ├── run_cat.sh                      # CAT liftover from M. fascicularis
│   │   ├── orf_status_pseudogenes.*        # ORF check of lifted-over genes
│   │   └── absent_genes_read_coverage.R    # confirm absent genes with read coverage
│   ├── 02_ampliconic_genes/
│   │   ├── ampliconic_gene_detection.ipynb # BLAT rounds 1-4, miniprot, filtering, gene trees
│   │   ├── family_loci_y.csv               # macaque loci per ampliconic gene family
│   │   └── apes_y_ampliconic_genes.tsv     # ape + macaque loci for the gene trees
│   ├── 03_ab_initio/
│   │   ├── run_tiberius.sh                 # Tiberius gene prediction
│   │   ├── run_augustus.sh                 # AUGUSTUS gene prediction
│   │   └── ab_initio_validation.ipynb      # compare with CAT, BLAST, filter, add novel genes
│   ├── 04_final_annotation/
│   │   └── merge_annotations.*             # CAT + ampliconic copies + novel genes → final GFF3
│   ├── plot_orthology_heatmap.R            # orthologous gene heatmap figure
│   └── results/
│       ├── {species}_chrY_annotation.gff3  # final Y gene annotation per species
│       ├── ampliconic_copies_filtered.tsv  # ampliconic gene copies that passed miniprot
│       └── gene_trees/                     # ampliconic gene family trees (newick)
│
├── 03_Y_sequence_classes/
│   ├── README.md                           # what each file does and the order to run them
│   ├── minimap2_X_vs_Y.sh                  # X-Y alignments for the PAR
│   ├── par_heterozygosity.sh               # read depth + heterozygous SNPs in the PAR
│   ├── ampliconic_sequence_detection_winnowmap.sh
│   ├── lastz_self_alignment.sh             # self-alignments for palindromes
│   ├── run_biser.sh                        # segmental duplications
│   ├── seq_class_annotation.ipynb          # PAR, satellites, ampliconic, palindromes,
│   │                                       # X-degenerate, X-transposed, integration
│   ├── segmental_duplications.ipynb
│   ├── telomere_status.ipynb
│   ├── plot_Y_sequence_classes.R           # sequence class figure
│   └── results/
│       ├── Y_sequence_classes.bed          # final integrated sequence classes
│       ├── PAR.bed
│       ├── satellites.bed
│       ├── ampliconic.bed
│       ├── palindromes.bed
│       ├── X_degenerate.bed
│       ├── segmental_duplications.tsv
│       └── telomere_status.tsv
│
└── 04_comparative/
    ├── 01_synteny_alignability/
    │   ├── mash_distances.sh               # distances for the CACTUS guide tree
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

Scripts were run on a SLURM cluster. Paths are set at the top of each script or in the first cell of each notebook and need to be changed before running.

---

## Workflow

The folders follow the order of the Methods section of the manuscript.

### 1. Curation of the X and Y chromosomes

**Read depth** (`01_curation/01_read_depth/`). HiFi reads were mapped to each species' own assembly and to the *M. fascicularis* T2T genome with pbmm2, and depth was calculated in 20 kb windows with mosdepth. `plot_depth.R` normalises depth by the median autosomal depth and plots it along the X and Y.

**Scaffold search** (`01_curation/02_scaffold_search/`). `scaffold_search_pipeline.ipynb` searches *M. fascicularis* X-linked ampliconic genes, Y-linked ampliconic genes and PAR genes against the guenon sex chromosomes and all unplaced scaffolds with BLASTN (≥90% identity, e-value ≤1e-5).

**Scaffold placement** (`01_curation/03_scaffold_placement/`). Hi-C reads were mapped with bwa mem and contact maps were made with PretextMap. Scaffolds were placed manually in PretextView, supported by HiFi reads bridging a scaffold and the X or Y. The curated maps were converted back to FASTA with `pretext-to-asm` from agptf:

```bash
pretext-to-asm \
    -a {Species}_reference_with_scaffolds.fasta \
    -p {Species}_Y_scaffolds_PAR_focused_X_Y_v3.pretext.agp_1 \
    -o {SP}_chrY_v3.fasta
```

The final AGP files are in `data/curated_assemblies/`.

**Repeat masking** (`01_curation/repeatmasker.sh`). RepeatMasker was run with the default primate library on the curated X and Y chromosomes, once soft-masked (`-xsmall`, used for gene prediction and BISER) and once hard-masked (used for the ampliconic, palindrome and X-degenerate analyses). These masked chromosomes are the input for the gene annotation and sequence class analyses.

### 2. Y gene annotation

1. **Liftover** (`01_cat_liftover/`): the *M. fascicularis* GFF3 is reformatted for CAT, genes are lifted over to the five male guenons via the CACTUS Y alignment, and lifted-over genes are checked for intact ORFs.
2. **Ampliconic genes** (`02_ampliconic_genes/`): `ampliconic_gene_detection.ipynb` finds copies of CDY, DAZ, HSFY, RBMY and TSPY with four rounds of BLAT, builds exon-resolved gene models per locus with miniprot, filters them on coverage (≥95%) and family-specific identity, and builds the gene trees (MACSE + IQ-TREE, rooted on *C. jacchus*).
3. **Ab initio prediction** (`03_ab_initio/`): Tiberius and AUGUSTUS are run on the soft-masked Y. `ab_initio_validation.ipynb` keeps Tiberius genes not found by CAT, translates them, searches them against Swiss-Prot with blastp, removes transposable-element hits and repeat-rich or fragmentary predictions, and uses AUGUSTUS as independent support.
4. **Final annotation** (`04_final_annotation/`): CAT genes, ampliconic copies and novel genes are combined into one GFF3 per species (`results/`).

`plot_orthology_heatmap.R` makes the orthologous gene heatmap from the orthology table (see 4).

### 3. Y sequence classes

All scripts are in `03_Y_sequence_classes/`; see the README in that folder for the run order. The shell scripts produce the alignments, `seq_class_annotation.ipynb` calls the PAR, satellite, ampliconic, palindromic, X-degenerate and X-transposed regions and integrates them into one class per position, and the results are written to `results/`.

Telomeric repeats were found with tidk before running `telomere_status.ipynb`:

```bash
for sp in ANI ASO CCE CPO EPA; do
  for chr in X Y; do
    tidk search --string TTAGGG --window 1000 \
        --output ${sp}_chr${chr}_v3 --dir tidk_out ${sp}_chr${chr}_v3.fasta
  done
done
```

For the female species (ALH, CHA, CRO), run the same command on the `_chrX_hap1` and `_chrX_hap2` files.

### 4. Comparative analyses

- **Synteny and alignability** (`01_synteny_alignability/`): CACTUS alignments of the X (16 species) and Y (13 species), synteny blocks with halSynteny, plotted with SyntenyPlotteR, and alignability with halCoverage, excluding centromeres in the T2T assemblies.
- **Orthology** (`02_orthology/`): Y-linked coding sequences of all species are grouped with OrthoFinder, and multi-copy genes are classified as ampliconic (≥97% protein identity) or multi-copy.
- **Selection** (`03_selection/`): dN/dS of single-copy Y and X genes in apes and Cercopithecinae with PAML codeml (M0 and branch models).

---

## Data availability

- Guenon genome assemblies and raw PacBio HiFi and Hi-C data: Jensen et al. (2026), [DOI](https://doi.org/10.64898/2026.09.14.751345)
- Curated guenon X and Y chromosomes: <Zenodo DOI / accession>
- Reference genomes: NCBI accessions listed under [Species](#species)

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
| tidk | 0.2.65 | telomeres |
| RepeatMasker | 4.1.5 | repeat masking |
| CACTUS | 2.9.0 | whole-chromosome alignments |
| CAT | <version> | annotation liftover |
| BLAT | 35 | ampliconic gene copies |
| miniprot | 0.18-r281 | ampliconic gene models |
| Tiberius | 2.0.0 | ab initio gene prediction |
| AUGUSTUS | 3.5.0 | ab initio gene prediction |
| gffread | 0.12.7 | CDS / protein extraction |
| gffcompare | 0.12.10 | comparison with CAT |
| BEDTools | 2.31.1 | interval operations |
| minimap2 | 2.30-r1287 | X-Y alignments |
| bcftools | <version> | heterozygous SNPs |
| Meryl | r977 | repetitive k-mers |
| Winnowmap2 | 2.03 | ampliconic regions |
| LASTZ | 1.04.52 | self-alignments |
| Palindrover | 0.1.5 | palindromes |
| MashMap | 3.1.3 | X-degenerate regions |
| BISER | 1.4 | segmental duplications |
| OrthoFinder | 3.1.5 | orthologous genes |
| MACSE | 2.07 | codon alignments |
| IQ-TREE | 3.1.1 | gene trees |
| PAML (codeml) | <version> | selection analyses |
| SyntenyPlotteR | 1.0.0 | synteny plots |

Conda environments are in `envs/`.

---

## Citation

If you use this code, please cite:

> FILL IN <

## Contact

Emma Diepeveen - emdi@birc.au.dk
