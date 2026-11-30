#!/bin/bash --login
#SBATCH --job-name=align_bam
#SBATCH --account=pawsey1168
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.out
# Align one shard of a run list against the tagged reference.
#
#   sbatch --array=1-8 research/03_align/02_align/slurm/align.slurm pleosporaceae
#   sbatch --array=1-1 --time=02:00:00 research/03_align/02_align/slurm/align.slurm \
#          pleosporaceae alternaria_clusters "--limit 3 --time-only"
#
# MEMORY IS SMALL ON PURPOSE. bowtie2 holds the index, which is 1.9 GB here, not the 100 G a
# kraken2 hash needed; the memory request is the CPU bill on Setonix, so it is sized to the
# index plus the samtools buffers. A wider index scope needs a larger request, not a habit.
#
# Shards are modular rather than contiguous, so every shard sees a mix of deep and shallow
# libraries and they finish together.
set -euo pipefail

LABEL="${1:-pleosporaceae}"
TARGET="${2:-alternaria_clusters}"
EXTRA="${3:-}"
SHARDS="${SLURM_ARRAY_TASK_COUNT:-1}"
SHARD="${SLURM_ARRAY_TASK_ID:-1}"
REPO="/scratch/pawsey1168/llenzo/crypt"

module load bowtie2/2.5.4--he96a11b_7
module load samtools/1.24--h9dcdb79_1
module load python/3.11.6   # the system python3 is 3.6.15

cd "$REPO"
echo "host $(hostname), shard ${SHARD}/${SHARDS}, ${SLURM_CPUS_PER_TASK} threads, ${LABEL}/${TARGET}"

# shellcheck disable=SC2086
time python3 research/03_align/02_align/align.py \
    --label "$LABEL" --target "$TARGET" \
    --shard "${SHARD}:${SHARDS}" --threads "${SLURM_CPUS_PER_TASK}" $EXTRA
echo "done"
