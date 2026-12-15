#!/bin/bash
# Mirror a directory tree to the Acacia TEAM bucket, one file per `cp`, and VERIFY.
#
#   tools/acacia_backup.sh research/predict/data/predicted predicted_cds
#   tools/acacia_backup.sh release/03_classify/raw/reports classify_reports
#
# Written 2026-12-02, after the scratch purge took db2 (never backed up), 64 of the 135
# predicted CDS, and all 3,120 classify reports. The reads survived because something was
# keeping them alive; everything else survived only in git, which holds no data.
#
# NEVER `cp --recursive`. aws-cli 2.13 on Setonix recreates the directory tree and copies NO
# FILES while exiting 0: a db0 CDS pull once reported 2,864 successes and put zero bytes on
# disk, and it surfaced only at kraken2-build time. Single-file cp works every time.
#
# VERIFY BEFORE TRUSTING. The upload loop counts what it sent; the listing counts what arrived;
# the script fails if they disagree. A backup that reports success without comparing is the
# thing this incident was made of.
set -uo pipefail

SRC="${1:?usage: acacia_backup.sh <source dir, repo-relative> <bucket prefix>}"
PREFIX="${2:?usage: acacia_backup.sh <source dir> <bucket prefix>}"
REPO="${REPO:-/scratch/pawsey1168/llenzo/crypt}"
BUCKET="${BUCKET:-pawsey1168-kraken-db}"
PROFILE="${PROFILE:-pawsey1168}"
ENDPOINT="https://projects.pawsey.org.au"

module load aws-cli/2.13.0
cd "$REPO" || exit 1
test -d "$SRC" || { echo "no such directory: $SRC" >&2; exit 1; }

mapfile -t FILES < <(find "$SRC" -type f -size +0 | sort)
echo "source   $SRC"
echo "target   s3://$BUCKET/$PREFIX/"
echo "files    ${#FILES[@]}"
[ "${#FILES[@]}" -eq 0 ] && { echo "nothing to upload" >&2; exit 1; }

sent=0
failed=0
for f in "${FILES[@]}"; do
    key="$PREFIX/${f#"$SRC"/}"
    if aws s3 cp "$f" "s3://$BUCKET/$key" --profile "$PROFILE" --endpoint-url "$ENDPOINT" \
            --only-show-errors; then
        sent=$((sent + 1))
    else
        echo "FAILED $f" >&2
        failed=$((failed + 1))
    fi
done

arrived=$(aws s3 ls "s3://$BUCKET/$PREFIX/" --recursive --profile "$PROFILE" \
    --endpoint-url "$ENDPOINT" | awk '$3 > 0' | wc -l)

echo "sent     $sent"
echo "failed   $failed"
echo "arrived  $arrived"
if [ "$failed" -ne 0 ] || [ "$arrived" -lt "${#FILES[@]}" ]; then
    echo "VERIFY FAILED: ${#FILES[@]} files on disk, $arrived non-empty objects in the bucket" >&2
    exit 1
fi
echo "verified: every file is in the bucket as a non-empty object"
