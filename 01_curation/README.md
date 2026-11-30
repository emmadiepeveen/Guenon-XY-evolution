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
│   ├── hic_mapping_pretextmap.sh
│   └── find_bridging_hifi_reads.sh
└── repeatmasker.sh
```

Run the folders in order (01 → 02 → 03), then `repeatmasker.sh` on the _curated_ chromosomes.

---

## 01_read_depth/

Read depth of the PacBio HiFi reads along the X and Y, used to find repeats that were collapsed in the original assemblies and to amplifications with the macaque.

| File | What it does | Output |
|------|--------------|--------|
| `map_hifi_to_own_assembly.sh` | Maps each species' HiFi reads to its own assembly, including all unplaced scaffolds (pbmm2), and calculates depth in 20 kb windows (mosdepth `--by 20000`). | `{SP}.regions.bed.gz` |
| `map_hifi_to_macaque.sh` | Same, but mapping to the *M. fascicularis* T2T genome. These depth files are also used in `02_Y_gene_annotation` to confirm absent genes. | `{SP}_vs_MacFas.regions.bed.gz` |
| `plot_depth.R` | Normalises depth by the median autosomal depth of each species and plots it along the X and Y. | figures below |

**Figure made by `plot_depth.R`**: Section "Mapping of guenon reads against macaque": normalised depth on the macaque X (500 kb bins) and Y (100 kb bins), all species overlaid → **Supplementary Figure 1**


---

## 02_scaffold_search/

`scaffold_search_pipeline.ipynb` searches *M. fascicularis* sex-linked genes against the assembled guenon sex chromosomes and the unplaced scaffolds of both haplotypes with BLASTN (≥90% identity, e-value ≤1e-5), to find unplaced scaffolds that belong to the X or Y.

- **Part 1, ampliconic genes:** X-linked families (largest coding exon of the longest isoform), Y-linked TSPY, HSFY and CDY (full gene), and DAZ and RBMY (exon by exon).
- **Part 2, PAR genes:** spliced CDS of the longest isoform of every gene in the macaque PAR.

**Output:** `X_ampliconic_scaffold_search.csv`, `Y_ampliconic_scaffold_search.csv` and `PAR_scaffold_search.csv`, with one row per gene family (or gene) per species: the number of hits on the X and Y and which unplaced scaffolds were hit.

---

## 03_scaffold_placement/

| File | What it does |
|------|--------------|
| `hic_mapping_pretextmap.sh` | Maps Hi-C reads to the assembly and unplaced scaffolds (bwa mem `-5SP -T0`), sorts by name (samtools), and makes a Hi-C contact map of the X, Y and scaffolds of interest (PretextMap). |
| `find_bridging_hifi_reads.sh` | Finds HiFi reads that align to both the X or Y and an unplaced scaffold, which confirms the link and gives the approximate position of the scaffold. |

The scaffolds were then placed manually in PretextViewAI, and the X and Y were curated together so that scaffolds spanning the PAR could be oriented correctly. The curated maps were exported as AGP (`data/curated_assemblies/`) and converted back to FASTA with agptf:

```bash
pretext-to-asm \
    -a {Species}_reference_with_scaffolds.fasta \
    -p {Species}_Y_scaffolds_PAR_focused_X_Y_v3.pretext.agp_1 \
    -o {SP}_chrY_v3.fasta
```

**Figure:** the final Hi-C maps per chromosome (**Supplementary Figure 2**) are screenshots from PretextViewAI, not made by a script.

---

## repeatmasker.sh

Runs RepeatMasker with the default primate library on the curated (v3) X and Y chromosomes, in two modes:

- **soft-masked** (`-xsmall`): input for gene prediction (Tiberius, AUGUSTUS), CACTUS and BISER
- **hard-masked** (default): input for the ampliconic region, palindrome and X-degenerate analyses

The `.out` files are also used to calculate satellite density and the repeat overlap of predicted genes.

**Output:** `softmasked/` and `hardmasked/` folders with `{SP}_chr{X,Y}_v3.fasta.masked`, `.out` and `.gff` per chromosome.
