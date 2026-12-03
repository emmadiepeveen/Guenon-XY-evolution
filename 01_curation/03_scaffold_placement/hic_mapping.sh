#!/bin/bash
#SBATCH -A your_account
#SBATCH -J hic_mapping
#SBATCH -t 12:00:00
#SBATCH -p main
#SBATCH -N 1
#SBATCH --cpus-per-task=24
#SBATCH --mem=100G
#SBATCH --array=0-7
#SBATCH --output=logs/hic_mapping_%A_%a.out
#SBATCH --error=logs/hic_mapping_%A_%a.err

# =============================================================================
# Map Hi-C reads of each guenon to its assembly including all unplaced
# scaffolds. The coordinate-sorted BAM is the input for extract_pretext_maps.sh,
# which makes the contact maps used for manual curation in PretextViewAI.
#
# Input : {Species}_reference_with_scaffolds_2X.fasta
#         Hi-C reads ({prefix}_R1_001.fastq.gz / _R2_001.fastq.gz)
# Output: {Species}_hic_namesorted.bam     name-sorted BAM
#         {Species}_hic_coordsorted.bam    coordinate-sorted, indexed BAM
#
# Tools : bwa v0.7.19-r1273, samtools v1.21
# Run   : sbatch hic_mapping.sh   (one array task per species)
#
# bwa mem options:
#   -5  : for split reads, mark the 5' alignment as primary (standard for Hi-C)
#   -S  : skip mate rescue
#   -P  : skip pairing; mates are aligned independently
#   -T0 : no minimum alignment score, keep all alignments
# =============================================================================

module load bioinfo-tools
module load bwa
module load samtools

# --- Settings (edit these) ---------------------------------------------------
HIC_DIR=/path/to/hic_reads
REF_DIR=/path/to/output/haplotype1_ref_with_scaffolds
OUT=/path/to/output/hic_mapping_wholegenome
THREADS=$SLURM_CPUS_PER_TASK

SPECIES=(
    Cercopithecus_cephus
    Allochrocebus_solatus
    Erythrocebus_patas
    Allenopithecus_nigroviridis
    Cercopithecus_pogonias
    Cercopithecus_roloway
    Allochrocebus_lhoesti
    Cercopithecus_hamlyni
)

# Hi-C file prefix per species (same order as SPECIES)
HIC_PREFIX=(
    P20658_101_S208_L004    # Cercopithecus_cephus        (one lane: L004)
    P20658_103_S3_L003      # Allochrocebus_solatus       (one lane: L003)
    P27852_101_S1           # Erythrocebus_patas          (L001 + L004)
    P27852_103_S2           # Allenopithecus_nigroviridis (L001 + L004)
    P27852_201_S3           # Cercopithecus_pogonias      (L001 + L004)
    P27852_203_S4           # Cercopithecus_roloway       (L001 + L004)
    P27852_302_S5           # Allochrocebus_lhoesti       (L001 + L004)
    P27852_303_S6           # Cercopithecus_hamlyni       (L001 + L004)
)

# "single" = one lane; "two" = L001 + L004 (same order as SPECIES)
NUM_LANES=(single single two two two two two two)
# -----------------------------------------------------------------------------

mkdir -p "$OUT" logs

SP=${SPECIES[$SLURM_ARRAY_TASK_ID]}
PREFIX=${HIC_PREFIX[$SLURM_ARRAY_TASK_ID]}
LANES=${NUM_LANES[$SLURM_ARRAY_TASK_ID]}
REF=$REF_DIR/${SP}_reference_with_scaffolds_2X.fasta

echo "=== $SP (Hi-C prefix: $PREFIX, lanes: $LANES) ==="

# --- Step 1: index the reference (only if not done yet) ----------------------
[ -f "$REF.bwt" ] || bwa index "$REF"

# --- Step 2: map Hi-C reads (per lane), drop unmapped reads -------------------
if [ "$LANES" == "single" ]; then
    echo "[$(date)] Mapping"
    bwa mem -5SP -T0 -t "$THREADS" "$REF" \
        "$HIC_DIR/${PREFIX}_R1_001.fastq.gz" \
        "$HIC_DIR/${PREFIX}_R2_001.fastq.gz" \
        | samtools view -b -F 4 - > "$OUT/${SP}_hic.bam"
else
    for LANE in L001 L004; do
        echo "[$(date)] Mapping $LANE"
        bwa mem -5SP -T0 -t "$THREADS" "$REF" \
            "$HIC_DIR/${PREFIX}_${LANE}_R1_001.fastq.gz" \
            "$HIC_DIR/${PREFIX}_${LANE}_R2_001.fastq.gz" \
            | samtools view -b -F 4 - > "$OUT/${SP}_hic_${LANE}.bam"
    done

    echo "[$(date)] Merging lanes"
    samtools merge -f "$OUT/${SP}_hic.bam" "$OUT/${SP}_hic_L001.bam" "$OUT/${SP}_hic_L004.bam"
    rm "$OUT/${SP}_hic_L001.bam" "$OUT/${SP}_hic_L004.bam"
fi

# --- Step 3: sort by read name -----------------------------------------------
echo "[$(date)] Sorting by name"
samtools sort -n -@ "$THREADS" -o "$OUT/${SP}_hic_namesorted.bam" "$OUT/${SP}_hic.bam"
rm "$OUT/${SP}_hic.bam"

# --- Step 4: sort by coordinate and index (needed to extract regions) -------
echo "[$(date)] Sorting by coordinate"
samtools sort -@ "$THREADS" -o "$OUT/${SP}_hic_coordsorted.bam" "$OUT/${SP}_hic_namesorted.bam"
samtools index "$OUT/${SP}_hic_coordsorted.bam"

echo "=== Done: $SP ==="
