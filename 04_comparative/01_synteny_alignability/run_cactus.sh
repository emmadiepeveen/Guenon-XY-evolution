#!/bin/bash
#SBATCH -A naiss2025-5-646
#SBATCH -J cactus
#SBATCH -t 24:00:00
#SBATCH -p main
#SBATCH -N 4
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
#SBATCH --output=logs/cactus_%x_%A_%a.out
#SBATCH --error=logs/cactus_%x_%A_%a.err

# Whole-chromosome alignments of the X and Y with CACTUS v2.9.0 (Singularity), in three steps:
#   sbatch run_cactus.sh mash                       # 1. Mash distances between the X chromosomes (-> guide_tree_branch_lengths.R)
#   sbatch run_cactus.sh cactus X                   # 2. CACTUS alignment of the X or Y (seqfile in data/cactus_seqfiles/)
#   sbatch run_cactus.sh cactus Y
#   sbatch --array=0-14 run_cactus.sh synteny X     # 3. halSynteny between species that are neighbours in the phylogeny
#   sbatch --array=0-11 run_cactus.sh synteny Y

STEP=$1
CHR=$2
chr=${CHR,,}

module load PDCOLD/24.11
module load singularity

SIF=/cfs/klemming/home/e/emmadpv/EMMA/output/CACTUS/cactus_v2.9.0.sif
CACTUS=/cfs/klemming/home/e/emmadpv/EMMA/output/CACTUS
HAL=$CACTUS/Final_All_chr${CHR}_alignment_v3.hal
run() { singularity exec --bind /cfs/klemming:/cfs/klemming $SIF "$@"; }

case $STEP in
mash)
    # soft-masked X chromosomes of all species
    ls /cfs/klemming/home/e/emmadpv/EMMA/references/*_X*.fasta > $CACTUS/fasta_list_X.txt
    run mash sketch -l $CACTUS/fasta_list_X.txt -o $CACTUS/all_chrX_sketch
    run mash dist $CACTUS/all_chrX_sketch.msh $CACTUS/all_chrX_sketch.msh > $CACTUS/all_chrX_distances.txt
    ;;

cactus)
    TMP=/cfs/klemming/projects/supr/sllstore2017021/EMMA/output/CACTUS/cactus_tmp_${chr}_v3
    mkdir -p $TMP
    export TMPDIR=$TMP
    run cactus \
        --binariesMode local \
        --maxCores 32 \
        --maxMemory 200G \
        --defaultDisk 50G \
        --workDir $TMP \
        $CACTUS/jobstore_${chr}_v3 \
        $CACTUS/seqfile_${CHR}_FINAL_all_apes_guenons_v3.txt \
        $HAL
    ;;

synteny)
    # species in phylogenetic order; each species is compared with the next one
    if [ "$CHR" = "X" ]; then
        SPECIES=(Cercopithecus_cephus Cercopithecus_roloway Cercopithecus_pogonias Cercopithecus_hamlyni
                 Erythrocebus_patas Allochrocebus_lhoesti Allochrocebus_solatus Allenopithecus_nigroviridis
                 Macaca_fascicularis Symphalangus_syndactylus Pongo_abelii Pongo_pygmaeus Gorilla_gorilla
                 Homo_sapiens Pan_troglodytes Pan_paniscus)
    else
        SPECIES=(Cercopithecus_cephus Cercopithecus_pogonias Erythrocebus_patas Allochrocebus_solatus
                 Allenopithecus_nigroviridis Macaca_fascicularis Symphalangus_syndactylus Pongo_abelii
                 Pongo_pygmaeus Gorilla_gorilla Homo_sapiens Pan_troglodytes Pan_paniscus)
    fi
    Q=${SPECIES[$SLURM_ARRAY_TASK_ID]}
    T=${SPECIES[$((SLURM_ARRAY_TASK_ID + 1))]}
    OUT=$CACTUS/Final_Synteny_${CHR}_v3
    mkdir -p $OUT
    run halSynteny --queryGenome $Q --targetGenome $T --minBlockSize 10000 $HAL $OUT/${Q}_vs_${T}_${chr}_v3.psl
    ;;

*)
    echo "Usage: run_cactus.sh mash | cactus X|Y | synteny X|Y" >&2
    exit 1
    ;;
esac
