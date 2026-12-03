#!/bin/bash
#SBATCH -A naiss2025-5-646
#SBATCH -J Tiberius
#SBATCH -t 12:00:00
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
export SINGULARITY_CACHEDIR="/cfs/klemming/projects/supr/sllstore2017021/EMMA/singularity_cache"
export SINGULARITY_TMPDIR="/cfs/klemming/projects/supr/sllstore2017021/EMMA/singularity_tmp"
export SINGULARITY_BIND="/cfs/klemming/projects/supr/sllstore2017021/EMMA:/cfs/klemming/projects/supr/sllstore2017021/EMMA"
mkdir -p "$SINGULARITY_CACHEDIR" "$SINGULARITY_TMPDIR"

SPECIES=(ANI ASO CCE CPO EPA)
SP=${SPECIES[$SLURM_ARRAY_TASK_ID]}
DIR=/cfs/klemming/projects/supr/sllstore2017021/EMMA/output/curated_final/chrom_files_v3
mkdir -p $DIR/tiberius

python /cfs/klemming/home/e/emmadpv/EMMA/Tiberius/tiberius.py --singularity \
    --genome $DIR/${SP}_chrY_v3.fasta \
    --model_cfg mammalia_softmasking_v2 \
    --batch_size 4 \
    --out $DIR/tiberius/${SP}_chrY_v3_tiberius.gtf
