# Read-based evidence for the PAR

The PAR is called in `seq_class_annotation.ipynb` from the X–Y alignments and the lifted-over *M. fascicularis* PAR genes. Parts of the PAR that are assembled on only one sex chromosome have no X–Y alignment and no X–Y Hi-C diagonal, and can be called X-degenerate by mistake. These segments were identified interactively with HiFi read evidence (heterozygous SNPs and read depth) together with the Hi-C map, and entered in the notebook as manual PAR intervals (`HET_PAR`, step 1). There is no separate script; this file describes the commands and the decision rule. The results are in Supplementary Table <n>.

## Principle

**Heterozygous SNPs per kb** is the number of positions per 1,000 bp where the HiFi reads show two different bases (allele balance 0.2–0.8). In a male:

- Sequence that exists only once (the X-specific X and the X-degenerate Y) cannot be heterozygous: almost no heterozygous sites.
- A PAR segment exists twice, once on the X and once on the Y. If only one of the two copies is in the assembly, the reads of both copies land on it, and the X–Y differences show up as heterozygous sites.
- If both copies are assembled, reads are placed on their own copy and heterozygosity stays balanced. The aligned PAR is therefore not a valid control. (In the most distal PAR, the X and Y copies can be so similar that some reads mix.)

**Read depth relative to the autosomes** is the supporting evidence: ~1 means two copies whose reads all land on one assembled copy; ~0.5 means one copy, or a PAR segment assembled on both chromosomes (reads split). Depth also drops when other copies of the same sequence are in the assembly, so it was not used on its own.

| Region in a male | Copies | Expected depth (× autosomal median) | Heterozygous SNPs |
|---|---|---|---|
| Autosome | 2 | 1 | autosomal level |
| X-specific X, X-degenerate Y | 1 | ~0.5 | ~0 |
| PAR assembled on both X and Y | 2, split over the two copies | ~0.5 on each | low |
| PAR assembled on one chromosome only | 2, on one assembled copy | ~1 | high |

**Decision rule:** a Y segment without an X copy was classified as PAR when it had many heterozygous sites (3.5–18 per kb: 25–150 times the one-copy controls, and comparable to or above the autosome), supported by Hi-C placement in the PAR, lifted-over macaque PAR genes, and depth above the single-copy level where the assembly allowed.

## Input

- HiFi reads mapped to each species' own assembly (pbmm2; `01_curation/01_read_depth/map_hifi_to_own_assembly.sh`), on the assembly version used for curation.
- Read depth in 20 kb windows from the same BAM (mosdepth `--by 20000`, without `-Q`, so reads with MAPQ 0 are counted).

## Commands

**Heterozygous SNPs on the X, the Y and one autosome** (bcftools v1.20, HiFi error model, SNPs only):

```bash
for chr in ${SP}X ${SP}Y ${SP}1; do
  bcftools mpileup -X pacbio-ccs -a AD -f $REF -r $chr $BAM | \
    bcftools call -mv | \
    bcftools view -v snps -i 'GT="het" && QUAL>30' | \
    bcftools query -f '%CHROM\t%POS\t[%AD]\n' | tr ',' '\t'
done > ${SP}_het_sites.tsv                 # chrom, position, ref depth, alt depth
```

**Heterozygous SNPs per kb in a region** (allele balance 0.2–0.8):

```bash
het_kb () { awk -v c=$1 -v s=$2 -v e=$3 '$1==c && $2>=s && $2<e {f=$4/($3+$4); if (f>=0.2 && f<=0.8) n++}
  END {printf "%s:%d-%d\t%.2f het/kb\n", c, s, e, n*1000/(e-s)}' ${SP}_het_sites.tsv; }

het_kb ASOY 0 394065          # candidate segment
het_kb ASOX 10000000 140000000  # control: X-specific X
het_kb ASO1 0 130000000       # control: autosome
```

**Read depth per region relative to the autosomes**: `plot_XY_depth.R` (in R, from the mosdepth file). It plots the depth along the X and Y with the autosomal median and half median, and `region_depth(chrom, from_Mb, to_Mb)` prints the median depth of a region and its ratio to the autosomal median:

```r
region_depth("CPOY", 1.044, 1.320)
# CPOY 1.04-1.32 Mb: 13 windows, median depth 6.9 (0.28 x autosomal)
```

For every candidate segment, the values were compared with an autosome, the X-specific X (10–140 Mb), the X-degenerate Y and the terminal segment of the X.

## Per species

- ***A. solatus*:** the first two Y scaffolds had no X copy in the assembly and could thus not be identified as PAR by XY alignment. They were strongly heterozygous (14.95 per kb; autosome 3.57; one-copy controls ≤0.13), carried macaque PAR genes and the telomeric repeat → PAR. The X tip without a Y partner showed the same pattern (PAR piece assembled on the X only).
- ***E. patas*:** one Y scaffold without an X copy was heterozygous throughout (5.17 per kb; autosome 1.54) and carried a macaque PAR gene → PAR. A second-haplotype scaffold placed in the Y PAR (hap2_scaffold_865) was the X copy of the neighbouring Y-PAR segment: 99.3–99.5% identical (minimap2 `-x asm20`, gap-compressed divergence `de`, aligned against the neighbouring Y-PAR without its own sequence in the target), absent from the X assembly, supported by HiFi reads, and with X–Y Hi-C contacts when placed on the X. It was moved to the X.
- ***C. pogonias*:** the PAR was assembled as a mosaic of scaffolds from both haplotypes. Heterozygosity and depth were measured per scaffold on the curation version and, with the Hi-C map, used to decide which scaffolds belong in the Y PAR (hap1_scaffold_771, 665, 787, 769 and 348), which belongs on the X (hap1_scaffold_523, the X copy of 665). Because the curation version still contained these duplicate pieces, several retained scaffolds had depths below the single-copy level; the decisions rest on heterozygosity and Hi-C.
- ***A. nigroviridis*, *C. cephus* and *M. fascicularis*:** the PAR was assembled on both chromosomes and called from the X–Y alignment only. For *A. nigroviridis* this was confirmed by the read evidence (the tip of the Y PAR, 0–220 kb: 0.28 heterozygous SNPs per kb; autosome 1.32).
