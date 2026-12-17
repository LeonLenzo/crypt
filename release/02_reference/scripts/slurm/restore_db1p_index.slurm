#!/bin/bash --login
#SBATCH --job-name=restore_db1p_index
#SBATCH --account=pawsey1168
#SBATCH --partition=copy
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=06:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
# Restore db1p's INDEX from Acacia, so the db1p arm can be classified without being rebuilt.
#
#   sbatch release/02_reference/scripts/slurm/restore_db1p_index.slurm
#
# Classifying needs the three .k2d files and nothing else -- classify.slurm stages exactly
# hash.k2d, opts.k2d and taxo.k2d into /dev/shm -- so db1p costs a 57.5 GB download and NO
# build at all, where db2 needs a build because its library is one step further on. The db1p
# arm has to come back for detect.slurm to run: it does both arms deliberately, because S5 and
# the arm comparison are only comparable when one pass of one code version produced them.
#
# The library is NOT pulled here. It was restored into db2 (restore_db2_library.slurm), which
# is the only thing that needs it; a second 104 GiB copy of the same sequences would buy
# nothing but scratch occupancy for the purge to eat.
set -euo pipefail

REPO="/scratch/pawsey1168/llenzo/crypt"
cd "$REPO"
bash tools/repo_sync.sh require-current

module load aws-cli/2.13.0
DEST="release/02_reference/data/db/db1p"
mkdir -p "$DEST"
for f in hash.k2d opts.k2d taxo.k2d; do
    if [ -s "$DEST/$f" ]; then echo "have $f"; continue; fi
    echo "pulling $f"
    aws s3 cp "s3://pawsey1168-kraken-db/db/build/db1p/$f" "$DEST/$f" \
        --profile pawsey1168 --endpoint-url https://projects.pawsey.org.au --only-show-errors
done

# VERIFY per key against the listing, not against an exit code.
module load aws-cli/2.13.0
fail=0
for f in hash.k2d opts.k2d taxo.k2d; do
    want=$(aws s3 ls "s3://pawsey1168-kraken-db/db/build/db1p/$f" \
        --profile pawsey1168 --endpoint-url https://projects.pawsey.org.au | awk '{print $3}')
    got=$(stat -c %s "$DEST/$f" 2>/dev/null || echo 0)
    echo "$f: $got of $want bytes"
    [ "$got" = "$want" ] || fail=1
done
[ "$fail" -eq 0 ] || { echo "VERIFY FAILED: an index file is absent or short" >&2; exit 1; }
echo "verified: db1p index restored"
