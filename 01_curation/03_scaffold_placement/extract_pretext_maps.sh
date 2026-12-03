#!/bin/bash
#SBATCH -A <your_account>
#SBATCH -J pretext_maps
#SBATCH -t 01:00:00
#SBATCH -p main
#SBATCH -N 1
#SBATCH --cpus-per-task=24
#SBATCH --mem=30G
#SBATCH --array=0-7
#SBATCH --output=logs/pretext_maps_%A_%a.out
#SBATCH --error=logs/pretext_maps_%A_%a.err

# =============================================================================
# Make Hi-C contact maps that contain only the sex chromosomes and the unplaced
# scaffolds of interest, for manual curation in PretextViewAI.
#
#   Male species  : Y + X + scaffolds with X/Y ampliconic genes or PAR genes
#                   (from ../02_scaffold_search), so X and Y can be curated
#                   together and PAR scaffolds oriented correctly
#   Female species: X (hap1) + X (hap2) + scaffolds of interest
#
# Input : {Species}_hic_coordsorted.bam (+ .bai)    from hic_mapping.sh
# Output: {Species}_Y_scaffolds_PAR_focused_X.pretext   (males)
#         {Species}_X_scaffolds.pretext                 (females)
#
# Tools : samtools v1.21, PretextMap v0.2.4
#         (PretextMap must be on the PATH, e.g. activate the conda environment
#         before running sbatch)
# Run   : sbatch extract_pretext_maps.sh   (one array task per species)
# =============================================================================

module load bioinfo-tools
module load samtools

# --- Settings (edit these) ---------------------------------------------------
BAM_DIR=/path/to/output/hic_mapping_wholegenome
OUT=/path/to/output/pretext_maps

SPECIES=(
    Allenopithecus_nigroviridis
    Allochrocebus_solatus
    Cercopithecus_cephus
    Cercopithecus_pogonias
    Erythrocebus_patas
    Cercopithecus_roloway
    Allochrocebus_lhoesti
    Cercopithecus_hamlyni
)

# Main chromosome per species: the Y for males, the hap1 X for females
CHROM=(ANIY ASOY CCEY CPOY EPAY CROX ALHX CHAX)

# Other sequences to include per species (same order as SPECIES)
SCAFFOLDS=(
    # Allenopithecus_nigroviridis
    "ANIX hap1_scaffold_xx etc "
    # Allochrocebus_solatus
    "ASOX hap1_scaffold_xx etc"
    # Cercopithecus_cephus
    "CCEX hap1_scaffold_xx etc"
    # Cercopithecus_pogonias
    "CPOX hap1_scaffold_xx etc"
    # Erythrocebus_patas
    "EPAX hap1_scaffold_xx etc"
    # Cercopithecus_roloway
    "CROX_hap2 hap1_scaffold_xx etc"
    # Allochrocebus_lhoesti
    "ALHX_hap2 hap1_scaffold_xx etc" 
    # Cercopithecus_hamlyni
    "CHAX_hap2 hap1_scaffold_xx etc"
)
# -----------------------------------------------------------------------------

mkdir -p "$OUT" logs

SP=${SPECIES[$SLURM_ARRAY_TASK_ID]}
MAIN=${CHROM[$SLURM_ARRAY_TASK_ID]}
INPUT_BAM=$BAM_DIR/${SP}_hic_coordsorted.bam

# Remove duplicate names: a region listed twice would add its reads twice
REGIONS=$(echo "$MAIN ${SCAFFOLDS[$SLURM_ARRAY_TASK_ID]}" | tr ' ' '\n' | awk 'NF && !seen[$0]++' | tr '\n' ' ')

if [[ "$MAIN" == *Y ]]; then
    PRETEXT=$OUT/${SP}_Y_scaffolds_PAR_focused_X.pretext
else
    PRETEXT=$OUT/${SP}_X_scaffolds.pretext
fi

echo "=== $SP (main: $MAIN, $(echo $REGIONS | wc -w) sequences) ==="

if [ ! -f "$INPUT_BAM" ]; then
    echo "ERROR: input BAM not found: $INPUT_BAM" >&2
    exit 1
fi

# Extract reads on the selected sequences, keep only the selected sequences in
# the header (@SQ lines), and build the contact map from the stream.
PATTERN=$(echo $REGIONS | tr ' ' '|')

samtools view -h "$INPUT_BAM" $REGIONS \
    | grep -E "^@HD|^@PG|^@SQ.*SN:($PATTERN)\s|^[^@]" \
    | PretextMap -o "$PRETEXT" --sortby length

echo "=== Done: $PRETEXT ==="
