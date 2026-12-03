#!/bin/bash
#SBATCH -A <your_account>
#SBATCH -J bridging_reads
#SBATCH -t 00:20:00
#SBATCH -p main
#SBATCH -N 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=20G
#SBATCH --output=logs/bridging_reads_%j.out
#SBATCH --error=logs/bridging_reads_%j.err

# =============================================================================
# Find PacBio HiFi reads that bridge an unplaced scaffold and the X or Y
# chromosome, to confirm that a scaffold is sex-linked and to find its
# approximate position. Uses split-read alignments (SA tag) in the BAM from
# ../01_read_depth/map_hifi_to_own_assembly.sh.
#
# Two kinds of bridges are reported:
#   1. scaffold <-> chromosome (X or Y)
#   2. scaffold <-> scaffold   (scaffolds that are linked to each other)
# For each bridge, the soft-clipping in the CIGAR shows which end of the
# scaffold the read continues from (START or END).
#
# Input : {Species}_scaffolds.bam (+ .bai)
# Output: {OUTDIR}/bridge_to_chrom.tsv              scaffold <-> chromosome
#         {OUTDIR}/bridge_scaffold_to_scaffold.tsv  scaffold <-> scaffold
#         {OUTDIR}/bridging_reads_chrom.txt         names of bridging reads
#         {OUTDIR}/per_scaffold/{scaffold}_reads.bam
#         {OUTDIR}/run.log                          summary, incl. chromosome
#                                                   positions in 100 kb bins
#
# Tools : samtools v1.21, python3 (standard library only)
#
# Run   : sbatch find_bridging_hifi_reads.sh <Species> <chromosome> <scaffold> [scaffold ...]
# e.g.  : sbatch find_bridging_hifi_reads.sh Cercopithecus_cephus CCEY hap1_scaffold_547
# =============================================================================

module load bioinfo-tools
module load samtools

# --- Settings (edit these) ---------------------------------------------------
BAM_DIR=/path/to/output/bam_scaffolds
OUT_BASE=/path/to/output/bam_scaffolds/bridging_reads_output
THREADS=$SLURM_CPUS_PER_TASK
# -----------------------------------------------------------------------------

if [ "$#" -lt 3 ]; then
    echo "Usage: $0 <Species> <chromosome> <scaffold> [scaffold ...]" >&2
    exit 1
fi

SPECIES=$1
CHROM=$2
shift 2
SCAFFOLDS=("$@")

BAM=$BAM_DIR/${SPECIES}_scaffolds.bam
OUTDIR=$OUT_BASE/${SPECIES}_${CHROM}
LOGFILE=$OUTDIR/run.log
mkdir -p "$OUTDIR/per_scaffold" logs
> "$LOGFILE"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOGFILE"; }

log "Species: $SPECIES | chromosome: $CHROM | scaffolds: ${SCAFFOLDS[*]}"

# --- Step 1: check that all names exist in the BAM header --------------------
for NAME in "$CHROM" "${SCAFFOLDS[@]}"; do
    if ! samtools view -H "$BAM" | grep -qP "SN:${NAME}(\t|$)"; then
        log "ERROR: '$NAME' not found in the BAM header"
        exit 1
    fi
done

# --- Step 2: extract reads aligned to each scaffold and merge ----------------
PER_SCAFFOLD_BAMS=()
for S in "${SCAFFOLDS[@]}"; do
    samtools view -@ "$THREADS" -F 4 -b "$BAM" "$S" > "$OUTDIR/per_scaffold/${S}_reads.bam"
    PER_SCAFFOLD_BAMS+=("$OUTDIR/per_scaffold/${S}_reads.bam")
done

samtools merge -@ "$THREADS" -f "$OUTDIR/all_scaffold_reads.bam" "${PER_SCAFFOLD_BAMS[@]}"
samtools index "$OUTDIR/all_scaffold_reads.bam"
log "Alignment records on the scaffolds: $(samtools view -c "$OUTDIR/all_scaffold_reads.bam")"

# --- Step 3: parse SA tags for bridging reads --------------------------------
SCAFFOLD_LIST=$(IFS=','; echo "${SCAFFOLDS[*]}")

python3 - "$OUTDIR/all_scaffold_reads.bam" "$CHROM" "$SCAFFOLD_LIST" \
    "$OUTDIR/bridge_to_chrom.tsv" \
    "$OUTDIR/bridge_scaffold_to_scaffold.tsv" \
    "$OUTDIR/bridging_reads_chrom.txt" << 'PYEOF'
import re
import subprocess
import sys

bam, chrom, scaffold_list, out_chrom, out_s2s, out_names = sys.argv[1:7]
scaffolds = set(scaffold_list.split(","))


def end_label(cigar):
    """Which end of the sequence the read continues from, based on the
    larger soft clip: left clip = START, right clip = END."""
    ops = re.findall(r"(\d+)([A-Z])", cigar)
    if not ops:
        return "unknown"
    left = int(ops[0][0]) if ops[0][1] == "S" else 0
    right = int(ops[-1][0]) if ops[-1][1] == "S" else 0
    if left > right:
        return f"START (left_soft_clip={left}bp)"
    if right > left:
        return f"END (right_soft_clip={right}bp)"
    return "MIDDLE (no dominant clip)"


# Sets: a read touching several scaffolds is in the merged BAM more than once
chrom_rows, s2s_rows, chrom_reads = set(), set(), set()

proc = subprocess.Popen(["samtools", "view", bam], stdout=subprocess.PIPE, text=True)
for line in proc.stdout:
    f = line.rstrip("\n").split("\t")
    if len(f) < 11:
        continue
    qname, flag, rname, pos, mapq, cigar = f[0], int(f[1]), f[2], f[3], f[4], f[5]
    strand = "-" if flag & 16 else "+"
    tags = {t.split(":", 2)[0]: t.split(":", 2)[2] for t in f[11:] if t.count(":") >= 2}
    if "SA" not in tags:
        continue

    for sa in filter(None, tags["SA"].split(";")):
        p = sa.split(",")
        if len(p) < 5:
            continue
        sa_rname, sa_pos, sa_strand, sa_cigar, sa_mapq = p[:5]

        # 1. scaffold <-> chromosome (record on scaffold, SA on chromosome)
        if rname in scaffolds and sa_rname == chrom:
            chrom_reads.add(qname)
            chrom_rows.add((qname, rname, pos, strand, cigar, end_label(cigar),
                            sa_pos, sa_strand, sa_cigar, sa_mapq, "primary_on_scaffold"))
        # 1. scaffold <-> chromosome (record on chromosome, SA on scaffold)
        if rname == chrom and sa_rname in scaffolds:
            chrom_reads.add(qname)
            chrom_rows.add((qname, sa_rname, sa_pos, sa_strand, sa_cigar, end_label(sa_cigar),
                            pos, strand, cigar, mapq, "primary_on_chrom"))
        # 2. scaffold <-> scaffold
        if rname in scaffolds and sa_rname in scaffolds and rname != sa_rname:
            s2s_rows.add((qname, rname, pos, strand, cigar, end_label(cigar),
                          sa_rname, sa_pos, sa_strand, sa_cigar, sa_mapq, end_label(sa_cigar)))
proc.wait()

with open(out_chrom, "w") as out:
    out.write("\t".join(["read_name", "scaffold", "scaffold_pos", "scaffold_strand",
                         "scaffold_cigar", "scaffold_end", "chrom_pos", "chrom_strand",
                         "chrom_cigar", "chrom_mapq", "source"]) + "\n")
    for row in sorted(chrom_rows):
        out.write("\t".join(row) + "\n")

with open(out_s2s, "w") as out:
    out.write("\t".join(["read_name", "anchor", "anchor_pos", "anchor_strand",
                         "anchor_cigar", "anchor_end", "target", "target_pos",
                         "target_strand", "target_cigar", "target_mapq", "target_end"]) + "\n")
    for row in sorted(s2s_rows):
        out.write("\t".join(row) + "\n")

with open(out_names, "w") as out:
    out.write("".join(r + "\n" for r in sorted(chrom_reads)))
PYEOF

# --- Step 4: summary ---------------------------------------------------------
N_CHROM=$(wc -l < "$OUTDIR/bridging_reads_chrom.txt")
N_S2S=$(awk 'NR > 1 {print $1}' "$OUTDIR/bridge_scaffold_to_scaffold.tsv" | sort -u | wc -l)
log "Reads bridging a scaffold and $CHROM: $N_CHROM"
log "Reads bridging two scaffolds:        $N_S2S"

if [ "$N_CHROM" -gt 0 ]; then
    log "Bridging reads per scaffold:"
    awk 'NR > 1 {print $1, $2}' "$OUTDIR/bridge_to_chrom.tsv" | sort -u \
        | awk '{print $2}' | sort | uniq -c | sort -rn | tee -a "$LOGFILE"

    log "Position on $CHROM (100 kb bins):"
    awk 'NR > 1 {print int($7 / 100000) * 100000}' "$OUTDIR/bridge_to_chrom.tsv" \
        | sort -n | uniq -c \
        | awk -v c="$CHROM" '{printf "  %s:%d-%d  (%d alignments)\n", c, $2, $2 + 100000, $1}' \
        | tee -a "$LOGFILE"
fi

if [ "$N_S2S" -gt 0 ]; then
    log "Scaffold pairs:"
    awk 'NR > 1 {print $1, $2, $7}' "$OUTDIR/bridge_scaffold_to_scaffold.tsv" | sort -u \
        | awk '{print $2, "<->", $3}' | sort | uniq -c | sort -rn | tee -a "$LOGFILE"
fi

log "Done. Results in $OUTDIR"
