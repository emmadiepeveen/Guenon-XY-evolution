#!/bin/bash
#SBATCH -A project
#SBATCH -J CAT_liftover
#SBATCH -t 08:00:00
#SBATCH -p main
#SBATCH -N 4
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
#SBATCH --output=logs/CAT_%j.out
#SBATCH --error=logs/CAT_%j.err

# Lift the M. fascicularis annotation over to the guenons with CAT (transMap only, no AUGUSTUS),
# using the CACTUS alignment of the curated chromosomes.
# Usage: sbatch run_cat.sh Y    # 5 male guenons
#        sbatch run_cat.sh X    # all 8 guenons

CHR=$1

module load PDCOLD/24.11
module load singularity
conda activate cattest
# CAT needs exactly these tool versions on PATH
export PATH="/path/to/env/.conda/envs/cattest/bin:$PATH"
export PATH="/path/to/env/bin/hal_wrappers:$PATH"
export PYTHONPATH="/path/to/env/Comparative-Annotation-Toolkit:$PYTHONPATH"
cd /Comparative-Annotation-Toolkit   # needed for the AUGUSTUS configs

CACTUS=/path/to/CACTUS
OUT=$CACTUS/CAT_${CHR,,}
MACFAS_GFF=/path/to/ref/MacFas_chr${CHR}_cat_ready.gff

TARGETS='"Cercopithecus_cephus","Cercopithecus_pogonias","Erythrocebus_patas","Allochrocebus_solatus","Allenopithecus_nigroviridis"'
if [ "$CHR" = "X" ]; then
    TARGETS="$TARGETS,\"Cercopithecus_roloway\",\"Cercopithecus_hamlyni\",\"Allochrocebus_lhoesti\""
fi

mkdir -p $OUT/logs
printf "[ANNOTATION]\nMacaca_fascicularis = %s\n" $MACFAS_GFF > $OUT/cat.config

luigi --module cat RunCat \
    --hal=$CACTUS/Final_All_chr${CHR}_alignment_v3.hal \
    --ref-genome=Macaca_fascicularis \
    --config=$OUT/cat.config \
    --target-genomes="($TARGETS)" \
    --binary-mode=local \
    --local-scheduler \
    --workers=16 \
    --work-dir=$OUT/work \
    --out-dir=$OUT/output \
    2>&1 | tee $OUT/logs/cat_run.log
