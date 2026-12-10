# 03_Y_sequence_classes
 
Classification of the sequence content of the five guenon Y chromosomes (and the *M. fascicularis* Y, for comparison) into PAR, satellite, ampliconic (including palindromes), X-degenerate, X-transposed and unclassified sequence, and the telomeres and segmental duplications of the curated sex chromosomes.
 
```
03_Y_sequence_classes/
├── minimap2_X_vs_Y.sh
├── par_read_evidence.md
├── plot_XY_depth.R
├── ampliconic_sequence_detection_winnowmap.sh
├── lastz_self_alignment.sh
├── run_biser.sh
├── seq_class_annotation.ipynb
├── plot_Y_sequence_classes.R
└── results/
    ├── Y_sequence_classes.tsv
    ├── Y_palindromes.tsv
    ├── Y_genes.tsv
    ├── Y_segmental_duplications.tsv
    ├── segmental_duplications_XY.tsv
    └── telomere_status.tsv
```
 
**Requires:** the curated X and Y chromosomes, their soft- and hard-masked versions and RepeatMasker `.out` files (`01_curation`), the CAT liftover and the final Y gene annotation (`02_Y_gene_annotation`).
 
---
 
## Run order
 
| Step | File | What it does |
|------|------|--------------|
| 1 | `minimap2_X_vs_Y.sh` | Aligns the Y to the X of the same species (minimap2 `-c`), used to locate the PAR. |
| 2 | `par_read_evidence.md`, `plot_XY_depth.R` | Heterozygous SNPs (bcftools) and read depth (`plot_XY_depth.R`, from the mosdepth windows) to find PAR segments assembled on only one sex chromosome. Done interactively; `par_read_evidence.md` describes the commands, the decision rule and the result per species (Supplementary Table 11). The segments are entered in the notebook as `HET_PAR`. |
| 3 | `ampliconic_sequence_detection_winnowmap.sh` | Counts repetitive 15-mers in the unmasked Y (Meryl), splits the hard-masked Y into 5 kb windows with a 1 kb step (bedtools) and aligns every window to the unmasked Y (Winnowmap2). |
| 4 | `lastz_self_alignment.sh` | Self-alignment of each Y with LASTZ (`--hspthresh=50000 --notransition --masking=5`), used to find palindromes. |
| 5 | `run_biser.sh` | Segmental duplications with BISER in the soft-masked assemblies (haplotype 1 with X and Y). |
| 6 | tidk (command below) | Telomeric repeats in 1 kb windows. |
| 7 | `seq_class_annotation.ipynb` | Sequence classes, telomeres and segmental duplications (see below). |
| 8 | `plot_Y_sequence_classes.R` | Sequence class figure. |
 
Steps 1–6 can be run in parallel. Step 6, in the folder with the chromosome FASTAs:
 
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
 
Steps 1–7 are run from top to bottom (later steps use results held in memory); steps 8 and 9 can be run on their own.
 
1. **PAR:** X–Y dotplots for manual inspection of the PAR boundary; PAR blocks from the minimap2 alignments (MAPQ ≥60, ≥50 kb, same orientation, first 4 Mb of the Y), macaque PAR genes lifted over by CAT, and the heterozygosity-based PAR segments (step 2 above), merged within 100 kb.
2. **Satellites:** satellite and centromeric satellite density in 50 kb windows (10 kb step) from the RepeatMasker `.out`; windows with ≥25% density are merged into satellite regions.
3. **Ampliconic regions:** Winnowmap alignments with ≥50% identity that are not self-alignments, merged within 50 kb, blocks ≥40 kb, plus the ampliconic gene copies.
4. **Palindromes:** Palindrover on the LASTZ self-alignments (≥97% identity, arms ≥50 kb); overlapping arms are merged, and arms with ≥80% satellite sequence are classified as satellite.
5. **X-degenerate regions:** MashMap of the hard-masked Y to the X (≥65% identity, ≥5 kb, one-to-one), collinear blocks (gaps ≤200 kb, ≥30 kb on the Y, merged within 100 kb), plus the X-degenerate genes (blastp of the macaque Y proteins outside the PAR against the X proteins, ≥65% identity).
6. **X-transposed regions:** MashMap matches with ≥99% identity outside the PAR (none found).
7. **Integration:** ampliconic and palindromic regions with ≥80% satellite sequence become satellite; every position gets one class by priority PAR > centromeric satellite > satellite > ampliconic > X-degenerate > unclassified.
8. **Telomeres:** telomeric windows (≥50 repeats per 1 kb) are merged into blocks (gaps ≤2 kb), and every chromosome end is classified as **terminal** (block ≥1.5 kb within 5 kb of the end), **partial** (shorter block within 5 kb), **non-terminal** (block ≥3 kb between 5 kb and 1 Mb from the end) or **absent**.
9. **Segmental duplications:** BISER pairs with ≥90% identity, longer copy ≥1 kb and <70% satellite sequence; per sex chromosome all pairs with at least one copy on it, split into intra- and interchromosomal, with the SD content after merging overlapping copies.
**Figures**
 
- X–Y dotplots per species (step 1), for inspection → **Made in notebook>**
- Telomere status of all sex chromosome ends (step 8) → **Supplementary Figure 3**
---
 
## plot_Y_sequence_classes.R
 
Reads `results/` and the *M. fascicularis* Y sequence classes of Zhang et al. (2025), which are used for the macaque instead of the classes from this pipeline.
 
**Figure:** sequence class map of each Y with segmental duplications, palindromes, genes and the ampliconic gene families (A), and the proportion of each class per species as an inset (B) → **Figure 1**
 
---
 
## results/
 
| File | Contents |
|------|----------|
| `Y_sequence_classes.tsv` | final class of every position of each Y |
| `Y_palindromes.tsv` | palindromes, one row per palindrome (start of the first arm to end of the second arm) |
| `Y_genes.tsv` | genes on each Y (from the final annotation and, for the macaque, NCBI) |
| `Y_segmental_duplications.tsv` | filtered SD copies on each Y, with their partner copy |
| `segmental_duplications_XY.tsv` | SD content of each X and Y: all, intrachromosomal, interchromosomal and inverted SDs |
| `telomere_status.tsv` | telomere class of each chromosome end |
