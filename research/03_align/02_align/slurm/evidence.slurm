#!/bin/bash --login
#SBATCH --job-name=align_evidence
#SBATCH --account=pawsey1168
#SBATCH --partition=work
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.out
# The shape of the evidence for ONE species across every BAM the sweep produced.
#
#   sbatch research/03_align/02_align/slurm/evidence.slurm [species_slug]
#
# *Puccinia graminis* by default, because it is the species that makes the question: the five
# runs carry 1,072,504 / 371,654 / 114,702 / 16,266 / 6,738 species-unique reads and the screen
# called it in only the first two. SRR14239691 is the "host only" rung of a published panel and
# sits third. A count cannot separate a sub-floor infection from a reference attracting reads;
# breadth, concentration, span and edit distance can, and they are only readable against the
# two runs where the screen confirmed the same species in the same index.
#
# ONE JOB, NOT AN ARRAY, for the reason recompose.slurm gives: every task writes into data/ and
# the filenames would have to be the only thing keeping them apart.
set -euo pipefail

REPO="/scratch/pawsey1168/llenzo/crypt"
WORK="${ALIGN_WORK:-/scratch/pawsey1168/llenzo/_align}"
SPECIES="${1:-puccinia_graminis}"

module load samtools/1.24--h9dcdb79_1
module load python/3.11.6
cd "$REPO"

for bam in "$WORK"/genus/bam_k50/*/*.bam; do
    [ -s "$bam" ] || continue
    case "$bam" in *.tmp.bam) continue;; esac
    echo "=== $(basename "$bam" .bam)"
    python3 research/03_align/02_align/species_evidence.py --bam "$bam" --species "$SPECIES"
done
echo "done"
