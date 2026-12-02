#!/bin/bash --login
#SBATCH --job-name=align_ksweep
#SBATCH --account=pawsey1168
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
# Sweep -k on one run against the real index, and check the scope fix at the same time.
#
#   sbatch research/03_align/02_align/slurm/k_sweep.slurm genus ERR12013043
#
# TWO QUESTIONS, ONE JOB. The ceiling rate decides k: at k=20 over 62 taxa, 21-54% of aligned
# reads were truncated, and a read truncated inside one species counts as species-unique when
# it may not be. And the composition decides whether the scope fix worked: S. lycopersici took
# the top fungal unique count on the Pleosporaceae index because P. triticina, Z. tritici and
# M. nivale were absent from it. With all three now in the index its unique count should
# collapse. If it does not, the problem is not scope and nothing production should run.
#
# Sweep BAMs go to bam_k<N>/ via --tag so they never mix with a production run.
set -euo pipefail

LABEL="${1:-genus}"
RUN="${2:-ERR12013043}"
REPO="/scratch/pawsey1168/llenzo/crypt"

module load bowtie2/2.5.4--he96a11b_7
module load samtools/1.24--h9dcdb79_1
module load python/3.11.6

cd "$REPO"
echo "host $(hostname), ${SLURM_CPUS_PER_TASK} threads, ${LABEL}, run ${RUN}"

for K in 50 100 200; do
    echo "=== k=${K} ==="
    time python3 research/03_align/02_align/align.py \
        --label "$LABEL" --run "$RUN" --tag "k${K}" -k "$K" \
        --threads "${SLURM_CPUS_PER_TASK}"
    python3 research/03_align/02_align/bam_composition.py \
        --bam "${ALIGN_WORK:-/scratch/pawsey1168/llenzo/_align}/${LABEL}/bam_k${K}/"*/"${RUN}.bam" \
        -k "$K"
done
echo "done"
