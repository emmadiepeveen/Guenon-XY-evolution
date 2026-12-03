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
    "ANIX hap1_scaffold_115 hap1_scaffold_125 hap1_scaffold_38 hap1_scaffold_517 hap1_scaffold_775 hap1_scaffold_971 hap1_scaffold_814 hap1_scaffold_505 hap1_scaffold_290 hap1_scaffold_386 hap2_scaffold_145 hap1_scaffold_1279 hap1_scaffold_663 hap1_scaffold_1410"
    # Allochrocebus_solatus
    "ASOX hap1_scaffold_1150 hap1_scaffold_178 hap1_scaffold_209 hap1_scaffold_33 hap1_scaffold_37 hap1_scaffold_471 hap1_scaffold_48 hap1_scaffold_49 hap1_scaffold_499 hap1_scaffold_51 hap1_scaffold_405 hap1_scaffold_111 hap1_scaffold_556 hap1_scaffold_1261 hap1_scaffold_1125 hap1_scaffold_599"
    # Cercopithecus_cephus
    "CCEX hap1_scaffold_1280 hap1_scaffold_513 hap1_scaffold_547 hap1_scaffold_787 hap2_scaffold_685"
    # Cercopithecus_pogonias
    "CPOX hap1_scaffold_128 hap1_scaffold_348 hap1_scaffold_523 hap1_scaffold_606 hap1_scaffold_665 hap1_scaffold_711 hap1_scaffold_727 hap1_scaffold_755 hap1_scaffold_769 hap1_scaffold_859 hap2_scaffold_105 hap2_scaffold_337 hap2_scaffold_95 hap1_scaffold_787 hap1_scaffold_552 hap1_scaffold_1456 hap1_scaffold_771 hap1_scaffold_162 hap1_scaffold_165 hap1_scaffold_1334 hap1_scaffold_45 hap2_scaffold_225"
    # Erythrocebus_patas
    "EPAX hap1_scaffold_103 hap1_scaffold_1085 hap1_scaffold_1163 hap1_scaffold_1176 hap1_scaffold_1276 hap1_scaffold_1439 hap1_scaffold_1601 hap1_scaffold_1746 hap1_scaffold_1845 hap1_scaffold_1892 hap1_scaffold_1975 hap1_scaffold_199 hap1_scaffold_2028 hap1_scaffold_209 hap1_scaffold_224 hap1_scaffold_249 hap1_scaffold_299 hap1_scaffold_366 hap1_scaffold_491 hap1_scaffold_537 hap1_scaffold_55 hap1_scaffold_590 hap1_scaffold_64 hap1_scaffold_663 hap1_scaffold_675 hap1_scaffold_725 hap1_scaffold_734 hap1_scaffold_735 hap1_scaffold_833 hap1_scaffold_836 hap1_scaffold_839 hap1_scaffold_86 hap2_scaffold_1524 hap2_scaffold_1569 hap2_scaffold_168 hap2_scaffold_1713 hap2_scaffold_1758 hap2_scaffold_679 hap2_scaffold_85 hap2_scaffold_865 hap2_scaffold_838 hap1_scaffold_1174 hap1_scaffold_973 hap1_scaffold_792 hap1_scaffold_255 hap2_scaffold_189 hap2_scaffold_197 hap1_scaffold_1832 hap1_scaffold_1258 hap1_scaffold_1028"
    # Cercopithecus_roloway
    "CROX_hap2 hap1_scaffold_57 hap1_scaffold_489 hap1_scaffold_88 hap2_scaffold_607 hap2_scaffold_59 hap2_scaffold_489 hap2_scaffold_90 hap2_scaffold_88"
    # Allochrocebus_lhoesti
    "ALHX_hap2 hap1_scaffold_1080 hap1_scaffold_1312 hap1_scaffold_1133 hap1_scaffold_1132 hap1_scaffold_1633 hap1_scaffold_1072 hap1_scaffold_72 hap1_scaffold_940 hap1_scaffold_967 hap1_scaffold_1808 hap2_scaffold_1447 hap2_scaffold_83"
    # Cercopithecus_hamlyni
    "CHAX_hap2 hap1_scaffold_56 hap2_scaffold_54 hap2_scaffold_141 hap2_scaffold_371"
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
