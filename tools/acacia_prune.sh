#!/bin/bash
# Delete one Acacia prefix, with the keys listed and counted BEFORE and verified AFTER.
#
#   tools/acacia_prune.sh pawsey1168-llenzo-kraken-db acacia db/busco/            # dry run
#   tools/acacia_prune.sh pawsey1168-llenzo-kraken-db acacia db/busco/ --execute
#
# DRY RUN IS THE DEFAULT. Deletion from object storage is irreversible and this project has
# just spent a day recovering from assuming something would still be there, so the inventory
# is printed and nothing is removed unless --execute is passed.
#
# The keys are written to logs/ first. That file is the record of what was deleted, which a
# count alone is not: "4,178 objects removed" does not say WHICH, and the next question after
# any deletion is always which.
#
# `aws s3 rm --recursive` is used for the deletion itself but never trusted: the prefix is
# re-listed afterwards and the script fails if anything remains. The cp --recursive bug on this
# cluster (directories created, no files copied, exit 0) is reason enough to verify every
# recursive operation here rather than reading the exit code.
set -uo pipefail

BUCKET="${1:?usage: acacia_prune.sh <bucket> <profile> <prefix> [--execute]}"
PROFILE="${2:?usage: acacia_prune.sh <bucket> <profile> <prefix> [--execute]}"
PREFIX="${3:?usage: acacia_prune.sh <bucket> <profile> <prefix> [--execute]}"
MODE="${4:-dry-run}"
ENDPOINT="https://projects.pawsey.org.au"
LOGDIR="${LOGDIR:-/scratch/pawsey1168/llenzo/crypt/tools/logs}"
STAMP=$(date +%Y%m%d_%H%M%S)
SAFE=$(echo "$PREFIX" | tr '/' '_')
KEYS="$LOGDIR/prune_${BUCKET}_${SAFE}${STAMP}.keys"

module load aws-cli/2.13.0
mkdir -p "$LOGDIR"

aws s3 ls "s3://$BUCKET/$PREFIX" --recursive --profile "$PROFILE" \
    --endpoint-url "$ENDPOINT" | awk '{print $3"\t"$4}' > "$KEYS"
COUNT=$(wc -l < "$KEYS")
BYTES=$(awk -F'\t' '{s+=$1} END {print s+0}' "$KEYS")

echo "bucket   s3://$BUCKET"
echo "prefix   $PREFIX"
echo "objects  $COUNT"
echo "size     $(awk -v b="$BYTES" 'BEGIN {printf "%.1f GB", b/1e9}')"
echo "keys     $KEYS"
[ "$COUNT" -eq 0 ] && { echo "nothing to delete"; exit 0; }

if [ "$MODE" != "--execute" ]; then
    echo "DRY RUN. Pass --execute to delete. First and last keys:"
    head -2 "$KEYS" | cut -f2 | sed 's/^/    /'
    tail -1 "$KEYS" | cut -f2 | sed 's/^/    /'
    exit 0
fi

echo "deleting ..."
aws s3 rm "s3://$BUCKET/$PREFIX" --recursive --profile "$PROFILE" \
    --endpoint-url "$ENDPOINT" --only-show-errors
REMAINING=$(aws s3 ls "s3://$BUCKET/$PREFIX" --recursive --profile "$PROFILE" \
    --endpoint-url "$ENDPOINT" | wc -l)
echo "remaining after delete: $REMAINING"
if [ "$REMAINING" -ne 0 ]; then
    echo "VERIFY FAILED: $REMAINING objects still under $PREFIX" >&2
    exit 1
fi
echo "verified: prefix is empty. $COUNT objects freed, keys recorded in $KEYS"
