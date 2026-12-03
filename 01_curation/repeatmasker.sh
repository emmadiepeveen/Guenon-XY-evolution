#!/bin/bash
#SBATCH -A <your_account>
#SBATCH -J repeatmasker
#SBATCH -t 04:00:00
#SBATCH -p main
#SBATCH -N 1
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
#SBATCH --array=0-10
#SBATCH --output=logs/repeatmasker_%A_%a.out
#SBATCH --error=logs/repeatmasker_%A_%a.err

# =============================================================================
# Repeat masking with RepeatMasker (default settings, primate repeats).
#
# Two modes, chosen with the first argument:
#
#   chrom  (default) — the curated (v3) X and Y chromosomes of the five male
#          guenons, plus the M. fascicularis Y. Each file is masked twice:
#            softmasked/ (-xsmall): gene prediction (Tiberius, AUGUSTUS),
#                                   CACTUS, satellite density
#            hardmasked/          : ampliconic regions, palindromes,
#                                   X-degenerate regions
#          sbatch repeatmasker.sh chrom
#
#   genome — the full haplotype 1 assemblies with the curated X and Y, used
#          for the satellite content of segmental duplications. Only the
#          repeat annotation is kept (.out, .gff, .tbl), not the masked FASTA.
#          Needs more time than the default:
#          sbatch --array=0-4 -t 24:00:00 repeatmasker.sh genome
#
# Output: {file}.masked, {file}.out, {file}.gff, {file}.tbl
#
# Tools : RepeatMasker v4.1.5
# =============================================================================

module load bioinfo-tools     # provides RepeatMasker on the cluster

# --- Settings (edit these) ---------------------------------------------------
CHROM_DIR=/path/to/output/curated_final/chrom_files_v3
MACFAS_Y=/path/to/MacFas_chrY.fasta
GENOME_DIR=/path/to/output/guenon_curated_assemblies
THREADS=$SLURM_CPUS_PER_TASK

CHROM_FILES=(
    $CHROM_DIR/ANI_chrX_v3.fasta
    $CHROM_DIR/ANI_chrY_v3.fasta
    $CHROM_DIR/ASO_chrX_v3.fasta
    $CHROM_DIR/ASO_chrY_v3.fasta
    $CHROM_DIR/CCE_chrX_v3.fasta
    $CHROM_DIR/CCE_chrY_v3.fasta
    $CHROM_DIR/CPO_chrX_v3.fasta
    $CHROM_DIR/CPO_chrY_v3.fasta
    $CHROM_DIR/EPA_chrX_v3.fasta
    $CHROM_DIR/EPA_chrY_v3.fasta
    $MACFAS_Y
)

GENOME_FILES=(
    $GENOME_DIR/ANI_hap1_updated.fasta
    $GENOME_DIR/ASO_hap1_updated.fasta
    $GENOME_DIR/CCE_hap1_updated.fasta
    $GENOME_DIR/CPO_hap1_updated.fasta
    $GENOME_DIR/EPA_hap1_updated.fasta
)
# -----------------------------------------------------------------------------

MODE=${1:-chrom}
mkdir -p logs

if [ "$MODE" == "chrom" ]; then
    FASTA=${CHROM_FILES[$SLURM_ARRAY_TASK_ID]}
    SOFT_DIR=$CHROM_DIR/softmasked
    HARD_DIR=$CHROM_DIR/hardmasked
    mkdir -p "$SOFT_DIR" "$HARD_DIR"

    echo "[$(date)] Soft-masking $FASTA"
    RepeatMasker -pa "$THREADS" -xsmall -gff -dir "$SOFT_DIR" "$FASTA"

    echo "[$(date)] Hard-masking $FASTA"
    RepeatMasker -pa "$THREADS" -gff -dir "$HARD_DIR" "$FASTA"

elif [ "$MODE" == "genome" ]; then
    FASTA=${GENOME_FILES[$SLURM_ARRAY_TASK_ID]}
    OUT_DIR=$GENOME_DIR/repeatmasker_hap1_out
    mkdir -p "$OUT_DIR"

    echo "[$(date)] Annotating repeats in $FASTA"
    RepeatMasker -pa "$THREADS" -xsmall -gff -dir "$OUT_DIR" "$FASTA"

    # Only the repeat annotation is needed
    rm "$OUT_DIR/$(basename "$FASTA").masked"

else
    echo "Unknown mode '$MODE' (use 'chrom' or 'genome')" >&2
    exit 1
fi

echo "[$(date)] Done"
