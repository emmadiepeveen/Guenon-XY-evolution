#!/bin/bash
#SBATCH -A your_account
#SBATCH -J hifi_own_assembly
#SBATCH -t 12:00:00
#SBATCH -p main
#SBATCH -N 1
#SBATCH --cpus-per-task=24
#SBATCH --mem=200G
#SBATCH --array=0-7
#SBATCH --output=logs/hifi_own_assembly_%A_%a.out
#SBATCH --error=logs/hifi_own_assembly_%A_%a.err

# =============================================================================
# Map PacBio HiFi reads of each guenon back to its own assembly, including all
# unplaced scaffolds, and calculate read depth to find collapsed repeats on the
# X and Y. The BAM files are also used to find HiFi reads that bridge unplaced
# scaffolds and the X or Y (../03_scaffold_placement/find_bridging_hifi_reads.sh).
#
# Input : {Species}_reference_with_scaffolds.fasta  (same reference as the
#         Hi-C mapping in ../03_scaffold_placement/hic_mapping_pretextmap.sh)
#         PacBio HiFi reads ({prefix}*cell*.ccsreads.fastq.gz)
# Output: {Species}_scaffolds.bam                      sorted BAM
#         {Species}_window20000.regions.bed.gz         depth in 20 kb windows
#
# Tools : pbmm2 v1.13.0, mosdepth v0.3.3
#         (mosdepth must be on the PATH, e.g. activate the conda environment
#         before running sbatch)
# Run   : sbatch map_hifi_to_own_assembly.sh   (one array task per species)
# =============================================================================

module load bioinfo-tools
module load pbmm2

# --- Settings (edit these) ---------------------------------------------------
REF_DIR=/path/to/output/haplotype1_ref_with_scaffolds
READS_DIR=/path/to/pacbio_hifi_reads
BAM_DIR=/path/to/output/bam_scaffolds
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
REF=$REF_DIR/${SPECIES}_reference_with_scaffolds.fasta
BAM=$BAM_DIR/${SPECIES}_scaffolds.bam
READS=$BAM_DIR/${SPECIES}_merged.fastq.gz

echo "=== $SPECIES ==="

# --- Step 1: merge reads of all SMRT cells and map ---------------------------
echo "[$(date)] Merging reads"
cat "$READS_DIR"/${PREFIX}*cell*.ccsreads.fastq.gz > "$READS"

echo "[$(date)] Mapping"
pbmm2 align --preset CCS --sort -j "$THREADS" "$REF" "$READS" "$BAM"
rm "$READS"

# --- Step 2: read depth in 20 kb windows -------------------------------------
echo "[$(date)] Depth"
mosdepth --by 20000 "$DEPTH_DIR/${SPECIES}_window20000" "$BAM"

echo "=== Done: $SPECIES ==="
