#!/bin/bash
#SBATCH -A naiss2025-5-646
#SBATCH -J biser
#SBATCH -t 07:00:00
#SBATCH -p main
#SBATCH -N 4
#SBATCH --cpus-per-task=12
#SBATCH --mem=340G
#SBATCH --array=0-5
#SBATCH --output=logs/biser_%A_%a.out
#SBATCH --error=logs/biser_%A_%a.err

# Segmental duplications with BISER in the soft-masked assemblies (haplotype 1 with X and Y).
# For M. fascicularis the NCBI genome is used, which is already soft-masked.

SPECIES=(Allenopithecus_nigroviridis Allochrocebus_solatus Cercopithecus_cephus Cercopithecus_pogonias Erythrocebus_patas MacFas)
sp=${SPECIES[$SLURM_ARRAY_TASK_ID]}
work=/cfs/klemming/home/e/emmadpv/EMMA/output/guenon_curated_assemblies/biser_output/$sp

if [ "$sp" = "MacFas" ]; then
    fa=/cfs/klemming/home/e/emmadpv/EMMA/references/MacFas/ncbi_dataset/data/GCF_037993035.2/GCF_037993035.2_T2T-MFA8v1.1_genomic.fna
else
    fa=$work/repeatmasker/${sp}_hap1_XY_v3.fasta.masked
fi
[ -s "$fa" ] || { echo "ERROR: soft-masked genome not found: $fa" >&2; exit 1; }

cd $work
rm -rf tmp output.elem
mkdir -p tmp
samtools faidx $fa

biser -o ${sp}_hap1_XY_v3.biser.bed \
      -t $SLURM_CPUS_PER_TASK \
      --gc-heap 1G \
      --keep-contigs \
      --keep-temp \
      --temp $work/tmp \
      $fa
