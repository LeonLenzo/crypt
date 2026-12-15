#!/bin/bash
#SBATCH --job-name=fetch125
#SBATCH --account=pawsey1168
#SBATCH --partition=copy
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --array=1-125%20
#SBATCH --output=/scratch/pawsey1168/llenzo/crypt/research/predict/logs/f125_%A_%a.out
#SBATCH --error=/scratch/pawsey1168/llenzo/crypt/research/predict/logs/f125_%A_%a.err

# ONE GENOME PER ARRAY TASK. The serial fetcher did ~3 in a few minutes; the limit is NCBI
# per-connection latency, not the data movers, so independent downloads parallelise cleanly.
# 20 concurrent is well under any NCBI contention threshold (the datasets CLI is one stream
# each). Into the SAME store the pilot used.
set -uo pipefail
R=/scratch/pawsey1168/llenzo/crypt
G=$R/02_classify/data/bronze/genomes
DATASETS=/software/projects/pawsey1168/llenzo/bin/datasets
mkdir -p "$G"
# LIST IS REQUIRED AND MUST BE PASSED WITH --export, because Setonix submits with
# --export=NONE: `LIST=data/x.tsv sbatch ...` sets the variable in the SUBMITTING shell and the
# job never sees it. On 2026-12-02 that silently re-fetched 64 accessions of the OLD list and
# reported 64 x COMPLETED, because the default below used to be data/rest125.tsv. A default
# that quietly processes the wrong worklist is worse than no default.
#
#   sbatch --export=LIST=data/missing_cds.tsv --array=1-64%20 research/predict/fetch125.slurm
LIST="${LIST:?LIST is required; submit with --export=LIST=data/<worklist>.tsv}"
row=$(tail -n +2 "$R/research/predict/$LIST" | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -z "$row" ] && exit 0
ACC=$(echo "$row" | cut -f1)
if [ -n "$(find "$G/$ACC" -name "*_genomic.fna" 2>/dev/null)" ]; then echo "skip $ACC (present)"; exit 0; fi
rm -rf "$G/$ACC"   # empty dir from a cancelled fetch would block the download
echo "fetch $ACC"
if "$DATASETS" download genome accession "$ACC" --include genome --filename "/tmp/$ACC.zip" >/dev/null 2>&1 \
   && unzip -oq "/tmp/$ACC.zip" -d "$G/$ACC.tmp" && mv "$G/$ACC.tmp" "$G/$ACC"; then
  echo "ok $ACC $(find "$G/$ACC" -name "*_genomic.fna" | wc -l) fasta"
else
  echo "FAILED $ACC"; rm -rf "$G/$ACC.tmp"; rm -f "/tmp/$ACC.zip"; exit 1
fi
rm -f "/tmp/$ACC.zip"
