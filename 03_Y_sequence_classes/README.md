# 03_Y_sequence_classes

Classification of the sequence content of the five guenon Y chromosomes (and the *M. fascicularis* Y, for comparison) into PAR, satellite, ampliconic (including palindromes), X-degenerate, X-transposed and unclassified sequence. This folder also contains the analyses of segmental duplications and telomeres of the curated sex chromosomes.

```
03_Y_sequence_classes/
├── minimap2_X_vs_Y.sh
├── par_heterozygosity.sh
├── ampliconic_sequence_detection_winnowmap.sh
├── lastz_self_alignment.sh
├── run_biser.sh
├── seq_class_annotation.ipynb
├── segmental_duplications.ipynb
├── telomere_status.ipynb
├── plot_Y_sequence_classes.R
└── results/
    ├── Y_sequence_classes.bed
    ├── PAR.bed
    ├── satellites.bed
    ├── ampliconic.bed
    ├── palindromes.bed
    ├── X_degenerate.bed
    ├── segmental_duplications.tsv
    └── telomere_status.tsv
```

**Requires:** the curated soft- and hard-masked X and Y chromosomes and RepeatMasker `.out` files (`01_curation`), and the final Y gene annotation (`02_Y_gene_annotation/results`).

---

## Run order

| Step | File | What it does |
|------|------|--------------|
| 1 | `minimap2_X_vs_Y.sh` | Aligns the Y to the X of the same species (minimap2 `-c`), used to locate the PAR. |
| 2 | `par_heterozygosity.sh` | Maps HiFi reads to the assembly and measures depth (mosdepth, 20 kb windows) and heterozygous SNP density (bcftools, allele balance 0.2–0.8), to find PAR segments assembled on only one sex chromosome. |
| 3 | `ampliconic_sequence_detection_winnowmap.sh` | Counts repetitive 15-mers in the unmasked Y (Meryl), splits the hard-masked Y into 5 kb windows with a 1 kb step (bedtools), and aligns every window to the unmasked Y (Winnowmap2). |
| 4 | `lastz_self_alignment.sh` | Self-alignment of each Y with LASTZ (`--hspthresh=50000 --notransition --masking=5`), used to find palindromes. |
| 5 | `run_biser.sh` | Finds segmental duplications with BISER in the soft-masked assemblies. |
| 6 | tidk (command below) | Finds telomeric repeats in 1 kb windows. |
| 7 | `seq_class_annotation.ipynb` | Calls all sequence classes and integrates them (see below). |
| 8 | `segmental_duplications.ipynb` | Filters and summarises the BISER output. |
| 9 | `telomere_status.ipynb` | Classifies every chromosome end by its telomere. |
| 10 | `plot_Y_sequence_classes.R` | Makes the sequence class figures. |

Steps 1–6 can be run in parallel. Step 6:

```bash
for sp in ANI ASO CCE CPO EPA; do
  for chr in X Y; do
    tidk search --string TTAGGG --window 1000 \
        --output ${sp}_chr${chr}_v3 --dir tidk_out ${sp}_chr${chr}_v3.fasta
  done
done
```

For the female species (ALH, CHA, CRO), run the same command on the `_chrX_hap1` and `_chrX_hap2` files.

---

## seq_class_annotation.ipynb

Run from top to bottom; later steps use results from earlier steps.

1. **PAR:** X-Y dotplots for manual inspection of the PAR boundary, PAR blocks from the minimap2 alignments (MAPQ ≥60, ≥50 kb, same orientation), merged with the heterozygosity-based PAR segments within 100 kb.
2. **Satellites:** satellite and centromeric satellite density in 50 kb windows (10 kb step) from the RepeatMasker `.out`; windows with ≥25% density are merged into satellite regions.
3. **Ampliconic regions:** keeps Winnowmap alignments with ≥50% identity that are not self-alignments, merges them within 50 kb, keeps blocks ≥40 kb, and adds the ampliconic gene copies.
4. **Palindromes:** runs Palindrover on the LASTZ self-alignments (≥97% identity, arms ≥50 kb) and merges the arms; arms with ≥80% satellite sequence are set aside as satellite.
5. **X-degenerate regions:** maps the hard-masked Y to the X with MashMap (≥65% identity, ≥5 kb, one-to-one), chains collinear blocks (gaps ≤200 kb, blocks ≥30 kb on the Y, merged within 100 kb), and adds the X-degenerate genes (blastp of macaque Y proteins against X proteins, ≥65% identity).
6. **X-transposed regions:** MashMap matches with ≥99% identity outside the PAR (none found).
7. **Integration:** reclassifies ampliconic and palindromic regions with ≥80% satellite sequence as satellite, then assigns one class to every position by priority: PAR > satellite > ampliconic > X-degenerate > unclassified.

**Output:** the BED files in `results/`.

---

## segmental_duplications.ipynb

Filters the BISER output (≥90% identity, longer copy ≥1 kb, <70% satellite content), keeps all SD pairs with at least one copy on the X or Y, classifies them as intrachromosomal or interchromosomal, and calculates the SD content per chromosome after merging overlapping copies.

**Output:** `results/segmental_duplications.tsv`

---

## telomere_status.ipynb

Reads the tidk output and merges telomeric windows (≥50 repeats per 1 kb, gaps ≤2 kb) into blocks. Each chromosome end is classified as **terminal** (block ≥1.5 kb within 5 kb of the end), **partial** (shorter block within 5 kb), **non-terminal** (block ≥3 kb between 5 kb and 1 Mb from the end) or **absent**.

**Figure:** telomere status of all sex chromosome ends → **Supplementary Figure 3**

**Output:** `results/telomere_status.tsv`

---

## plot_Y_sequence_classes.R

Reads `results/Y_sequence_classes.bed`, the palindromes, the segmental duplications and the gene annotation.

**Figures**

- Sequence class map of each Y chromosome with ampliconic gene tracks, palindromes and segmental duplications → **Figure 1**
- Proportion of each sequence class per guenon species (stacked barplot) → **Figure1** 
- Gene density per sequence class → **Supplementary Table 6**

---

## results/

| File | Contents |
|------|----------|
| `Y_sequence_classes.bed` | final integrated class for every position of each Y |
| `PAR.bed` | PAR intervals |
| `satellites.bed` | satellite and centromeric satellite regions |
| `ampliconic.bed` | ampliconic regions (alignment-based + ampliconic genes) |
| `palindromes.bed` | palindrome arms |
| `X_degenerate.bed` | X-degenerate regions |
| `segmental_duplications.tsv` | filtered SDs on the X and Y, intra- or interchromosomal |
| `telomere_status.tsv` | telomere class of each chromosome end |
