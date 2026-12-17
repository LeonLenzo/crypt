#!/bin/bash --login
#SBATCH --job-name=archive_reports
#SBATCH --account=pawsey1168
#SBATCH --partition=copy
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
# Archive one arm's kraken2 reports to Acacia, and verify they arrived.
#
#   sbatch release/03_classify/scripts/slurm/archive_reports.slurm db2
#
# RUN THIS AS SOON AS AN ARM FINISHES CLASSIFYING, not when someone remembers. The reports live
# in raw/ on scratch and are never copied down, which was a deliberate decision about repo size
# and an accidental decision about durability: on 2026-12-02 all 3,120 of them (1,560 runs x two
# arms) were found gone, taken by the 21-day purge. Every published number survived, because
# detections and the supplementary tables are tracked, but the evidence BEHIND a detection did
# not, and re-deriving it costs a db2 rebuild plus 310 core-hours per arm.
#
# The copy partition, because this is data movement and not compute.
set -euo pipefail

ARM="${1:?usage: archive_reports.slurm <arm>, e.g. db2}"
REPO="/scratch/pawsey1168/llenzo/crypt"
SRC="release/03_classify/data/raw/reports/${ARM}"

cd "$REPO"
test -d "$SRC" || { echo "no reports at $SRC; has the arm been classified?" >&2; exit 1; }
echo "host $(hostname), arm ${ARM}"
echo "reports on disk: $(find "$SRC" -name '*.report.tsv' | wc -l)"

REPO="$REPO" tools/acacia_backup.sh "$SRC" "run/reports/${ARM}"
echo "done"
