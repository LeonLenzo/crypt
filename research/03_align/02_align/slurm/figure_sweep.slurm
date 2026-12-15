#!/bin/bash --login
#SBATCH --job-name=align_figsweep
#SBATCH --account=pawsey1168
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.out
# The data behind the two method supplements, one array task per control-ladder run.
#
#   sbatch --array=1-4 research/03_align/02_align/slurm/figure_sweep.slurm
#
# S_k wants, per run: the k sweep on the GENUS index (20/50/100/200), the composition at each
# k, and the read-level k=50 against k=200 comparison. S_scope wants the same run aligned
# against the PLEOSPORACEAE index, which is the family-scoped comparison.
#
# Four runs rather than one because a method supplement resting on a single field sample
# invites exactly the objection it exists to answer. The four are the control ladder the
# detection-space panels already draw, from a spore library to an uninfected plant, so the
# supplement and the main figures share their exemplars.
#
# k=20 is included and the earlier k=20 number is NOT reused: it was measured on the 62-taxon
# index, and a ceiling rate is a property of the reference as much as of k.
set -euo pipefail

TARGET="ladder"
SHARD="${SLURM_ARRAY_TASK_ID:-1}"
SHARDS="${SLURM_ARRAY_TASK_COUNT:-1}"
REPO="/scratch/pawsey1168/llenzo/crypt"
WORK="${ALIGN_WORK:-/scratch/pawsey1168/llenzo/_align}"

module load bowtie2/2.5.4--he96a11b_7
module load samtools/1.24--h9dcdb79_1
module load python/3.11.6

cd "$REPO"
RUN=$(python3 - "$TARGET" "$SHARD" "$SHARDS" <<'PY'
import csv, sys
target, shard, shards = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
path = f"research/03_align/02_align/data/runs_{target}.tsv"
with open(path, newline="", encoding="utf-8") as fh:
    rows = [r["run"] for r in csv.DictReader(fh, delimiter="\t")]
print(rows[(shard - 1) % len(rows)])
PY
)
echo "host $(hostname), shard ${SHARD}/${SHARDS}, run ${RUN}, ${SLURM_CPUS_PER_TASK} threads"

for K in 20 50 100 200; do
    echo "=== genus k=${K} ${RUN} ==="
    python3 research/03_align/02_align/align.py --label genus --target "$TARGET" \
        --run "$RUN" --tag "k${K}" -k "$K" --threads "${SLURM_CPUS_PER_TASK}"
    python3 research/03_align/02_align/bam_composition.py \
        --bam "${WORK}/genus/bam_k${K}/"*/"${RUN}.bam" -k "$K"
done

echo "=== read-level k=50 against k=200, ${RUN} ==="
python3 research/03_align/02_align/compare_k.py \
    --low "${WORK}/genus/bam_k50/"*/"${RUN}.bam" --low-k 50 \
    --high "${WORK}/genus/bam_k200/"*/"${RUN}.bam"

echo "=== family scope (Pleosporaceae), ${RUN} ==="
python3 research/03_align/02_align/align.py --label pleosporaceae --target "$TARGET" \
    --run "$RUN" --tag "family" -k 50 --threads "${SLURM_CPUS_PER_TASK}"
python3 research/03_align/02_align/bam_composition.py \
    --bam "${WORK}/pleosporaceae/bam_family/"*/"${RUN}.bam" -k 50
echo "done"
