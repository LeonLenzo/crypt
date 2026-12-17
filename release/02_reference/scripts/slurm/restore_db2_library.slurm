#!/bin/bash --login
#SBATCH --job-name=restore_db2_library
#SBATCH --account=pawsey1168
#SBATCH --partition=copy
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=08:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
# Restore db1p's Kraken2 LIBRARY from Acacia, as db2's starting point.
#
#   sbatch release/02_reference/scripts/slurm/restore_db2_library.slurm
#
# db2 is db1p's two tiers plus 135 predicted CDS, so db1p's library IS db2's library minus the
# extras. The purge took db2 entirely and 4,883 of 5,302 CDS directories are now empty, which
# would mean 1,525 fresh NCBI downloads of sequence we already hold -- except that db1p's whole
# library survived on Acacia (5,293 .fna and 5,294 .txt, 104.4 GiB) because it was backed up
# whole for exactly this reason. Restoring it and adding only the extras skips the refetch.
#
# The copy partition, because this is data movement and nothing else. --export=NONE is the
# default on Setonix, so every path is set here rather than inherited: a dropped variable is
# how a 64-task array once processed the wrong worklist with 64 x COMPLETED.
set -euo pipefail

REPO="/scratch/pawsey1168/llenzo/crypt"
cd "$REPO"

bash tools/repo_sync.sh require-current

bash tools/acacia_restore.sh db/build/db1p/library \
    release/02_reference/data/db/db2/library 8
bash tools/acacia_restore.sh db/build/db1p/taxonomy \
    release/02_reference/data/db/db2/taxonomy 8

echo "=== what landed"
find release/02_reference/data/db/db2/library -type f -size +0 | wc -l
du -sh release/02_reference/data/db/db2
echo "done"
