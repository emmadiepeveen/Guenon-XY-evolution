#!/bin/bash
#SBATCH -A naiss2025-5-646
#SBATCH -J ampliconic_seq
#SBATCH -t 03:00:00
#SBATCH -p main
#SBATCH -N 4
#SBATCH --cpus-per-task=24
#SBATCH --mem=128G
#SBATCH --array=0-5
#SBATCH --output=logs/ampliconic_%A_%a.out
#SBATCH --error=logs/ampliconic_%A_%a.err

# Align overlapping 5 kb windows of the hard-masked Y to the unmasked Y with Winnowmap2;
# the alignments are filtered and merged into ampliconic regions in seq_class_annotation.ipynb.

BASE=/cfs/klemming/projects/supr/sllstore2017021/EMMA
OUTDIR=$BASE/output/seqclass_y/ampliconic_v3
SPECIES=(ANI ASO CCE CPO EPA MacFas)
sp=${SPECIES[$SLURM_ARRAY_TASK_ID]}
T=$SLURM_CPUS_PER_TASK
mkdir -p $OUTDIR
rm -rf $OUTDIR/${sp}_merylDB

if [ "$sp" = "MacFas" ]; then
    unmasked=$BASE/output/pretext_Y/MacFas_chrY.fasta
    masked=$BASE/Scripts/repeatmasker_out/hardmasked/MacFas_chrY.fasta.masked
else
    unmasked=$BASE/output/curated_final/chrom_files_v3/${sp}_chrY_v3.fasta
    masked=$BASE/output/curated_final/chrom_files_v3/hardmasked/${sp}_chrY_v3.fasta.masked
fi
pre=$OUTDIR/${sp}_chrY

# 1. the 0.02% most frequent 15-mers of the unmasked Y (down-weighted by Winnowmap)
meryl count k=15 threads=$T output $OUTDIR/${sp}_merylDB $unmasked
meryl print greater-than distinct=0.9998 $OUTDIR/${sp}_merylDB > $OUTDIR/${sp}_repetitive_k15.txt

# 2. 5 kb windows with a 1 kb step of the hard-masked Y
samtools faidx $masked
cut -f1,2 ${masked}.fai > $pre.genome.txt
bedtools makewindows -g $pre.genome.txt -w 5000 -s 1000 -i srcwinnum > ${pre}_windows.bed
bedtools getfasta -fi $masked -bed ${pre}_windows.bed > ${pre}_windows.fasta

# 3. align the windows to the unmasked Y; unmapped reads removed, secondary alignments kept
winnowmap --MD -W $OUTDIR/${sp}_repetitive_k15.txt -ax map-pb -t $T $unmasked ${pre}_windows.fasta \
    | samtools view -bh -F 4 - \
    | samtools sort -@ $T -o ${pre}_windows.sorted.bam
samtools index ${pre}_windows.sorted.bam
