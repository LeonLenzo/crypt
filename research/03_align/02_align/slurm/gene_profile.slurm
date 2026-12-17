#!/bin/bash --login
#SBATCH --job-name=gene_profile
#SBATCH --account=pawsey1168
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
# Per-base depth along one gene in every BAM, to ask whether a pile of reads is a transcript
# or a peak.
#
#   sbatch research/03_align/02_align/slurm/gene_profile.slurm puccinia_graminis PGT21_000609
#
# PGT21_000609 is the question: it holds 110,583 of the 114,702 *P. graminis*-unique reads in
# SRR14239691, the host-only rung of a published panel, and it is ALSO the second busiest gene
# of the species in ERR12013043, where the screen genuinely called it. So it cannot be
# dismissed as a junk reference, and the count cannot distinguish the two cases. The shape of
# the depth along it can: a conserved domain pulling cross-mapped traffic is a narrow peak with
# bare flanks, a transcribed gene is broad.
#
# The same gene in all five BAMs, in one job, so the comparison is not assembled from separate
# runs of different code.
set -euo pipefail

REPO="/scratch/pawsey1168/llenzo/crypt"
WORK="${ALIGN_WORK:-/scratch/pawsey1168/llenzo/_align}"
SPECIES="${1:?usage: gene_profile.slurm <species_slug> <gene>}"
GENE="${2:?usage: gene_profile.slurm <species_slug> <gene>}"

module load samtools/1.24--h9dcdb79_1
module load python/3.11.6
cd "$REPO"

for bam in "$WORK"/genus/bam_k50/*/*.bam; do
    [ -s "$bam" ] || continue
    case "$bam" in *.tmp.bam) continue;; esac
    echo "=== $(basename "$bam" .bam)"
    python3 research/03_align/02_align/gene_profile.py \
        --bam "$bam" --species "$SPECIES" --gene "$GENE"
done
echo "done"
