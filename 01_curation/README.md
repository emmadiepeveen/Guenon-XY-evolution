# 01_curation

Manual curation of the guenon X and Y chromosomes: assessing collapsed repeats, finding unplaced sex-linked scaffolds, placing them with Hi-C and HiFi reads, and repeat masking the curated chromosomes.

```
01_curation/
├── 01_read_depth/
│   ├── map_hifi_to_own_assembly.sh
│   ├── map_hifi_to_macaque.sh
│   └── plot_depth.R
├── 02_scaffold_search/
│   └── scaffold_search_pipeline.ipynb
├── 03_scaffold_placement/
│   ├── hic_mapping.sh
│   ├── extract_pretext_maps.sh
│   └── find_bridging_hifi_reads.sh
└── repeatmasker.sh
```

Run the folders in order (01 → 02 → 03), then `repeatmasker.sh` on the curated chromosomes.

---

## 01_read_depth/

Read depth of the HiFi reads along the X and Y, used to find repeats that were collapsed in the original assemblies and to compare copy number with the macaque.

| File | What it does | Output |
|------|--------------|--------|
| `map_hifi_to_own_assembly.sh` | Maps each species' HiFi reads to its own assembly, including all unplaced scaffolds (pbmm2), and calculates depth in 20 kb windows (mosdepth `--by 20000`). The BAM is also used to find bridging reads in `03_scaffold_placement`. | `{Species}_scaffolds.bam`, `{Species}_window20000.regions.bed.gz` |
| `map_hifi_to_macaque.sh` | Same, but mapping to the *M. fascicularis* T2T genome. These depth files are also used in `02_Y_gene_annotation` to confirm absent genes. | `{Species}_macaque.bam`, `{Species}_macaque_window20000.regions.bed.gz` |
| `plot_depth.R` | Normalises depth by the median autosomal depth of each species and plots it along the X and Y. | figures below |

**Figures made by `plot_depth.R`**

- Section "Mapping of guenon reads against macaque": normalised depth on the macaque X (500 kb bins) and Y (100 kb bins), all species overlaid → **Supplementary Figure 1**
---

## 02_scaffold_search/

`scaffold_search_pipeline.ipynb` searches *M. fascicularis* sex-linked genes against the assembled guenon sex chromosomes and the unplaced scaffolds of both haplotypes with BLASTN (≥90% identity, e-value ≤1e-5), to find scaffolds that belong to the X or Y.

- **Part 1, ampliconic genes:** X-linked families (largest coding exon of the longest isoform), Y-linked TSPY, HSFY and CDY (full gene), and DAZ and RBMY (exon by exon).
- **Part 2, PAR genes:** spliced CDS of the longest isoform of every gene in the macaque PAR.

**Output:** `X_ampliconic_scaffold_search.csv`, `Y_ampliconic_scaffold_search.csv` and `PAR_scaffold_search.csv`, with one row per gene family (or gene) per species: the number of hits on the X and Y and which unplaced scaffolds were hit.

---

## 03_scaffold_placement/

Run `hic_mapping.sh` first, then `extract_pretext_maps.sh`. `find_bridging_hifi_reads.sh` is run per species for the scaffolds you want to check.

| File | What it does | Output |
|------|--------------|--------|
| `hic_mapping.sh` | Maps Hi-C reads to the assembly including all unplaced scaffolds (bwa mem `-5SP -T0`), removes unmapped reads, and sorts the BAM by read name and by coordinate (samtools). | `{Species}_hic_namesorted.bam`, `{Species}_hic_coordsorted.bam` |
| `extract_pretext_maps.sh` | Extracts the reads on the sex chromosomes and the scaffolds of interest (found in `02_scaffold_search`) and makes a contact map of only these sequences (PretextMap). For males the map contains the Y, the X and their scaffolds, so the X and Y are curated together; for females it contains both X haplotypes and their scaffolds. | `{Species}_Y_scaffolds_PAR_focused_X.pretext` (males), `{Species}_X_scaffolds.pretext` (females) |
| `find_bridging_hifi_reads.sh` | Finds HiFi reads with split alignments (SA tag) between an unplaced scaffold and the X or Y, or between two scaffolds. Reports where on the chromosome the reads land (100 kb bins) and which end of the scaffold they continue from. Usage: `sbatch find_bridging_hifi_reads.sh <Species> <chromosome> <scaffold> [scaffold ...]` | `bridge_to_chrom.tsv`, `bridge_scaffold_to_scaffold.tsv`, `run.log` |

The scaffolds were then placed manually in PretextViewAI, using the bridging reads as a guide for their position, and the X and Y were curated together so that scaffolds spanning the PAR could be oriented correctly. The curated maps were exported as AGP (`data/curated_assemblies/`) and converted back to FASTA with agptf:

```bash
pretext-to-asm \
    -a {Species}_reference_with_scaffolds.fasta \
    -p {Species}_Y_scaffolds_PAR_focused_X_Y_v3.pretext.agp_1 \
    -o {SP}_chrY_v3.fasta
```

**Figures:** the final Hi-C maps per chromosome (**Supplementary Figure 2**) are screenshots from PretextViewAI, not made by a script.

---

## repeatmasker.sh
 
Runs RepeatMasker (default settings, primate repeats) in two modes:
 
**`chrom`** masks the curated X and Y chromosomes of the five male guenons and the *M. fascicularis* Y twice:
 
- **soft-masked** (`-xsmall`): input for gene prediction (Tiberius, AUGUSTUS), CACTUS and the satellite density
- **hard-masked**: input for the ampliconic region, palindrome and X-degenerate analyses
```bash
sbatch repeatmasker.sh chrom
```
 
**`genome`** annotates the repeats in the full haplotype 1 assemblies that include the curated X and Y. Only the annotation (`.out`) is kept; it is used for the satellite content of segmental duplications in `03_Y_sequence_classes`.
 
```bash
sbatch --array=0-4 -t 24:00:00 repeatmasker.sh genome
```
 
**Output:** `softmasked/` and `hardmasked/` (chrom mode) or `repeatmasker_hap1_out/` (genome mode), with `.masked`, `.out`, `.gff` and `.tbl` files.
