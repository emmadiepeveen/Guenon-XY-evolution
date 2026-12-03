#!/bin/bash
#SBATCH -A your_account
#SBATCH -J hifi_macaque
#SBATCH -t 20:00:00
#SBATCH -p main
#SBATCH -N 1
#SBATCH --cpus-per-task=24
#SBATCH --mem=200G
#SBATCH --array=0-7
#SBATCH --output=logs/hifi_macaque_%A_%a.out
#SBATCH --error=logs/hifi_macaque_%A_%a.err

# =============================================================================
# Map PacBio HiFi reads of each guenon to the M. fascicularis T2T genome
# (GCF_037993035.2) and calculate read depth. Depth is later normalised by the
# median autosomal depth per species (plot_depth.R).
# The depth files are also used to confirm genes that are absent in guenons
# (02_Y_gene_annotation/01_cat_liftover/absent_genes_read_coverage.R).
#
# Input : macaque_T2T.mmi                   pbmm2 index of the macaque genome
#         PacBio HiFi reads ({prefix}*cell*.ccsreads.fastq.gz)
# Output: {Species}_macaque.bam             sorted BAM
#         {Species}_macaque_window20000.regions.bed.gz  depth in 20 kb windows
#
# Tools : pbmm2 v1.13.0, mosdepth v0.3.3
#         (mosdepth must be on the PATH, e.g. activate the conda environment
#         before running sbatch)
# Run   : sbatch map_hifi_to_macaque.sh   (one array task per species)
#
# The index was made once with:
#   pbmm2 index --preset CCS GCF_037993035.2_genomic.fna macaque_T2T.mmi
# =============================================================================

module load bioinfo-tools
module load pbmm2

# --- Settings (edit these) ---------------------------------------------------
MACAQUE_REF=/path/to/macaque_T2T.mmi
READS_DIR=/path/to/pacbio_hifi_reads
BAM_DIR=/path/to/output/bam_macaque
DEPTH_DIR=/path/to/output/depth
THREADS=$SLURM_CPUS_PER_TASK

SPECIES_LIST=(
    Cercopithecus_cephus
    Allochrocebus_solatus
    Erythrocebus_patas
    Allenopithecus_nigroviridis
    Cercopithecus_pogonias
    Cercopithecus_roloway
    Allochrocebus_lhoesti
    Cercopithecus_hamlyni
)

# PacBio file prefix per species
declare -A PACBIO=(
    [Cercopithecus_cephus]=pt_*
    [Allochrocebus_solatus]=pt_*
    [Erythrocebus_patas]=pt_*
    [Allenopithecus_nigroviridis]=pt_*
    [Cercopithecus_pogonias]=pt_*
    [Cercopithecus_roloway]=pt_*
    [Allochrocebus_lhoesti]=pt_*
    [Cercopithecus_hamlyni]=pt_*
)
# -----------------------------------------------------------------------------

mkdir -p "$BAM_DIR" "$DEPTH_DIR" logs

SPECIES=${SPECIES_LIST[$SLURM_ARRAY_TASK_ID]}
PREFIX=${PACBIO[$SPECIES]}
BAM=$BAM_DIR/${SPECIES}_macaque.bam
READS=$BAM_DIR/${SPECIES}_merged.fastq.gz

echo "=== $SPECIES ==="

# --- Step 1: merge reads of all SMRT cells and map ---------------------------
echo "[$(date)] Merging reads"
cat "$READS_DIR"/${PREFIX}*cell*.ccsreads.fastq.gz > "$READS"

echo "[$(date)] Mapping to macaque T2T"
pbmm2 align --preset CCS --sort -j "$THREADS" "$MACAQUE_REF" "$READS" "$BAM"
rm "$READS"

# --- Step 2: read depth in 20 kb windows -------------------------------------
echo "[$(date)] Depth"
mosdepth --by 20000 "$DEPTH_DIR/${SPECIES}_macaque_window20000" "$BAM"

echo "=== Done: $SPECIES ==="
