#!/bin/bash --login
#SBATCH --job-name=align_recompose
#SBATCH --account=pawsey1168
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
# Re-measure composition for every BAM the sweep produced, one file per run.
#
#   sbatch research/03_align/02_align/slurm/recompose.slurm
#
# ONE JOB, NOT AN ARRAY, and that is the point: the array that produced these BAMs had four
# tasks writing composition_genus_bam_k50.tsv and the last one won. The filename now carries the
# run, and running sequentially means nothing races even if the naming were wrong again.
set -euo pipefail

REPO="/scratch/pawsey1168/llenzo/crypt"
WORK="${ALIGN_WORK:-/scratch/pawsey1168/llenzo/_align}"

module load samtools/1.24--h9dcdb79_1
module load python/3.11.6
cd "$REPO"

for K in 20 50 100 200; do
    for bam in "$WORK"/genus/bam_k${K}/*/*.bam; do
        [ -s "$bam" ] || continue
        case "$bam" in *.tmp.bam) continue;; esac
        echo "=== genus k=${K} $(basename "$bam" .bam)"
        python3 research/03_align/02_align/bam_composition.py --bam "$bam" -k "$K"
    done
done

for bam in "$WORK"/pleosporaceae/bam_family/*/*.bam; do
    [ -s "$bam" ] || continue
    case "$bam" in *.tmp.bam) continue;; esac
    echo "=== family $(basename "$bam" .bam)"
    python3 research/03_align/02_align/bam_composition.py --bam "$bam" -k 50
done
echo "done"
