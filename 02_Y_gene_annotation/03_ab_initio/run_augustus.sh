#!/bin/bash
#SBATCH -A >project<
#SBATCH -J augustus
#SBATCH -t 02:00:00
#SBATCH -p main
#SBATCH -N 4
#SBATCH --cpus-per-task=24
#SBATCH --mem=40G
#SBATCH --array=0-4
#SBATCH --output=logs/augustus_%A_%a.out
#SBATCH --error=logs/augustus_%A_%a.err

# AUGUSTUS gene prediction on each soft-masked Y chromosome (01_curation/repeatmasker.sh)

SPECIES=(ANI ASO CCE CPO EPA)
SP=${SPECIES[$SLURM_ARRAY_TASK_ID]}
DIR=/chrom_files/softmasked
mkdir -p $DIR/augustus_out

augustus --species=human --softmasking=1 --gff3=on $DIR/${SP}_chrY.fasta.masked \
    > $DIR/augustus_out/${SP}_chrY_augustus.gff3
