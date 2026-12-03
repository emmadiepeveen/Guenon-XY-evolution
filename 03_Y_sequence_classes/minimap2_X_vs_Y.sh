#!/bin/bash
#SBATCH -A <project
#SBATCH -J XY_minimap2
#SBATCH -t 10:00:00
#SBATCH -p main
#SBATCH -N 1
#SBATCH --cpus-per-task=24
#SBATCH --mem=40G
#SBATCH --array=0-5
#SBATCH --output=logs/minimap2_XY_%A_%a.out
#SBATCH --error=logs/minimap2_XY_%A_%a.err

# Align the Y (query) to the X (target) of the same species, used to locate the PAR by XY alignment


SPECIES=(ANI ASO CCE CPO EPA MacFas)
SP=${SPECIES[$SLURM_ARRAY_TASK_ID]}
OUTDIR=/seqclass_y/PAR/XY_alignments
mkdir -p $OUTDIR

if [ "$SP" = "MacFas" ]; then
    DIR=/path/to/macfas
    X=$DIR/MacFas_chrX.fasta; Y=$DIR/MacFas_chrY.fasta
else
    DIR=/curated_final/chrom_files
    X=$DIR/${SP}_chrX.fasta; Y=$DIR/${SP}_chrY.fasta
fi

minimap2 -c -t $SLURM_CPUS_PER_TASK $X $Y > $OUTDIR/${SP}_chrX_vs_chrY.paf
