#!/bin/bash
#SBATCH -A naiss2025-5-646
#SBATCH -J lastz_self
#SBATCH -t 24:00:00
#SBATCH -p main
#SBATCH -N 4
#SBATCH --cpus-per-task=24
#SBATCH --mem=40G
#SBATCH --array=0-5
#SBATCH --output=logs/lastz_%A_%a.out
#SBATCH --error=logs/lastz_%A_%a.err

# Self-alignment of each Y with LASTZ, used to find palindromes (Palindrover is run in seq_class_annotation.ipynb).
# --notransition: only transversions seed alignments, --hspthresh/--masking reduce hits in repetitive sequence

conda activate guenons

SPECIES=(ANI ASO CCE CPO EPA MacFas)
SP=${SPECIES[$SLURM_ARRAY_TASK_ID]}
OUTDIR=/cfs/klemming/home/e/emmadpv/EMMA/output/seqclass_y/palindrome_v3
mkdir -p $OUTDIR

if [ "$SP" = "MacFas" ]; then
    Y=/cfs/klemming/home/e/emmadpv/EMMA/output/pretext_Y/MacFas_chrY.fasta
else
    Y=/cfs/klemming/home/e/emmadpv/EMMA/output/curated_final/chrom_files_v3/${SP}_chrY_v3.fasta
fi

lastz $Y --self \
    --hspthresh=50000 \
    --notransition \
    --masking=5 \
    --format=general:name1,zstart1,end1,name2,strand2,zstart2+,end2+,id%,cigarx \
    > $OUTDIR/${SP}_self-alignments.lz
