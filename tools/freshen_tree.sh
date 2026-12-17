#!/bin/bash
# The weekly keep-alive for everything on scratch that is NOT the reads.
#
# Setonix submits with --export=NONE, so this loads its own module and assumes no environment.
#
# NO require-current, deliberately, unlike freshen_reads.sh. This job touches atimes and reads
# no tracked input, so a diverged or behind checkout cannot make it do the wrong thing -- while
# aborting on one would mean the tree it protects quietly expires. The reasons to not run must
# be fewer than the reasons to run for a keep-alive to be worth having.
set -uo pipefail
module load python/3.11.6
cd /scratch/pawsey1168/llenzo/crypt || exit 1
mkdir -p release/01_cohort/scripts/slurm/logs
echo "host     $(hostname)"
echo "started  $(date -Is)"
SECONDS=0

# WHAT IS PROTECTED, and why each one is here rather than re-derivable:
#   --tracked                     every git-tracked file. The purge took 1,110 of them on
#                                 2026-12-15 and another 42 on 2026-12-17, including
#                                 detect.slurm, which broke a queued job in the rebuild.
#   release/02_reference/data/db  db1p and db2. db2 was lost entirely once; it is ~165 GB and
#                                 about 10 h of node time to rebuild.
#   research/predict/data/predicted  the 135 predicted CDS: the ONLY input in the reference
#                                 chain that cannot be re-downloaded. 64 were lost once.
#   /scratch/.../_align           the bowtie2 genus index (26 GB, 1 h 16 m to build) and the
#                                 BAMs the alignment evidence is measured from.
python3 -u tools/freshen_tree.py --tracked \
    release/02_reference/data/db \
    research/predict/data/predicted \
    /scratch/pawsey1168/llenzo/_align
rc=$?
echo "exit     $rc after ${SECONDS}s"
echo "finished $(date -Is)"
exit $rc
