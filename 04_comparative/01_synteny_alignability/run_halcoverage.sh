#!/bin/bash
#SBATCH -A naiss2025-5-646
#SBATCH -J halCoverage
#SBATCH -t 24:00:00
#SBATCH -p main
#SBATCH -N 1
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
#SBATCH --output=logs/halcoverage_%j.out
#SBATCH --error=logs/halcoverage_%j.err

# Alignability: halCoverage with every species as reference, combined into one matrix
# (% of the reference covered by each query).
# Usage: sbatch run_halcoverage.sh X   (or Y)

CHR=$1

module load PDCOLD/24.11
module load singularity

SIF=/cfs/klemming/home/e/emmadpv/EMMA/output/CACTUS/cactus_v2.9.0.sif
HAL=/cfs/klemming/home/e/emmadpv/EMMA/output/CACTUS/Final_All_chr${CHR}_alignment_v3.hal
OUTDIR=/cfs/klemming/home/e/emmadpv/EMMA/output/CACTUS/coverage_${CHR,,}_v3
run() { singularity exec --bind /cfs/klemming:/cfs/klemming $SIF "$@"; }
mkdir -p $OUTDIR

GENOMES=$(run halStats --genomes $HAL)

# one halCoverage run per reference genome; finished genomes are skipped when the job is restarted
for ref in $GENOMES; do
    [ -s $OUTDIR/$ref.cov ] && continue
    run halCoverage $HAL $ref > $OUTDIR/$ref.cov.tmp && mv $OUTDIR/$ref.cov.tmp $OUTDIR/$ref.cov
done

# matrix: row = reference, column = query, value = % of the reference covered at least once by the query
python3 - $OUTDIR coverage_matrix_${CHR}.csv $GENOMES <<'PYEOF'
import sys, csv, os
outdir, name, genomes = sys.argv[1], sys.argv[2], sys.argv[3:]
with open(f"{outdir}/{name}", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow([""] + genomes)
    for ref in genomes:
        rows = {}
        for line in open(f"{outdir}/{ref}.cov").readlines()[1:]:
            if line.strip():
                g, covered = [p.strip() for p in line.split(",")][:2]
                rows[g] = int(covered)
        total = rows.get(ref)
        w.writerow([ref] + [round(100 * rows.get(g, 0) / total, 2) if total else 0.0 for g in genomes])
PYEOF
