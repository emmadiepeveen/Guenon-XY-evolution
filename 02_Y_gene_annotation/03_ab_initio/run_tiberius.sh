#!/bin/bash
#SBATCH -A <project>
#SBATCH -J Tiberius
#SBATCH -t 04:00:00
#SBATCH -p main
#SBATCH -N 4
#SBATCH --cpus-per-task=64
#SBATCH --mem=220G
#SBATCH --array=0-4
#SBATCH --output=logs/tiberius_%A_%a.out
#SBATCH --error=logs/tiberius_%A_%a.err

# Tiberius gene prediction on each curated Y chromosome

module load PDCOLD/24.11
module load singularity

# keep the Singularity cache out of the home directory (quota)
export SINGULARITY_CACHEDIR="/path/to/dir/singularity_cache"
export SINGULARITY_TMPDIR="/path/to/dir/singularity_tmp"
export SINGULARITY_BIND=""
mkdir -p "$SINGULARITY_CACHEDIR" "$SINGULARITY_TMPDIR"

SPECIES=(ANI ASO CCE CPO EPA)
SP=${SPECIES[$SLURM_ARRAY_TASK_ID]}
DIR=chrom_files
mkdir -p $DIR/tiberius

python tiberius.py --singularity \
    --genome $DIR/${SP}_chrY.fasta \
    --model_cfg mammalia_softmasking_v2 \
    --batch_size 4 \
    --out $DIR/tiberius/${SP}_chrY_tiberius.gtf
