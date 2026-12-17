#!/bin/bash
# Pull one Acacia prefix back onto scratch, one file per `cp`, and VERIFY BY KEY AND SIZE.
#
#   tools/acacia_restore.sh db/build/db1p/library release/02_reference/data/db/db2/library
#   tools/acacia_restore.sh db/build/db1p/taxonomy release/02_reference/data/db/db2/taxonomy
#
# The mirror of acacia_backup.sh, written 2026-12-17 when the purge's second bill came in: the
# CDS tree looked intact at 5,302 directories and held 419 actual cds_from_genomic.fna. A
# directory count is not an inventory, and neither is `du`.
#
# NEVER `cp --recursive`. aws-cli 2.13 on Setonix recreates the tree and copies NO FILES while
# exiting 0 -- that is how 2,864 "successful" db0 pulls put zero bytes on disk and surfaced
# only at kraken2-build time. Single-file cp, parallel through xargs, works every time.
#
# VERIFICATION IS PER KEY, NOT A COUNT. Every listed object must exist locally at exactly the
# listed size; the script prints what is missing or short and exits non-zero. Counts agreeing
# is not the same as the right bytes being in the right place, and this project has twice been
# misled by a total that matched.
set -uo pipefail

PREFIX="${1:?usage: acacia_restore.sh <bucket prefix> <dest dir, repo-relative> [workers]}"
DEST="${2:?usage: acacia_restore.sh <bucket prefix> <dest dir, repo-relative> [workers]}"
WORKERS="${3:-8}"
REPO="${REPO:-/scratch/pawsey1168/llenzo/crypt}"
BUCKET="${BUCKET:-pawsey1168-kraken-db}"
PROFILE="${PROFILE:-pawsey1168}"
ENDPOINT="https://projects.pawsey.org.au"

module load aws-cli/2.13.0
cd "$REPO" || exit 1
mkdir -p "$DEST" || exit 1

PREFIX="${PREFIX%/}"
LIST=$(mktemp)
trap 'rm -f "$LIST"' EXIT

# key<TAB>bytes for every non-empty object under the prefix. --recursive is safe for LISTING;
# it is only cp --recursive that drops files.
aws s3 ls "s3://$BUCKET/$PREFIX/" --recursive --profile "$PROFILE" --endpoint-url "$ENDPOINT" \
    | awk -v OFS='\t' '$3 > 0 {key=$4; for (i=5; i<=NF; i++) key=key" "$i; print key, $3}' > "$LIST"

n=$(wc -l < "$LIST")
echo "source   s3://$BUCKET/$PREFIX/"
echo "dest     $DEST"
echo "objects  $n"
[ "$n" -eq 0 ] && { echo "nothing to restore" >&2; exit 1; }

export BUCKET PROFILE ENDPOINT PREFIX DEST
cut -f1 "$LIST" | xargs -P "$WORKERS" -I{} bash -c '
    key="$1"
    rel="${key#"$PREFIX"/}"
    out="$DEST/$rel"
    mkdir -p "$(dirname "$out")"
    if [ -s "$out" ]; then exit 0; fi
    aws s3 cp "s3://$BUCKET/$key" "$out" --profile "$PROFILE" --endpoint-url "$ENDPOINT" \
        --only-show-errors || echo "FAILED $key" >&2
' _ {}

missing=0
short=0
while IFS=$'\t' read -r key bytes; do
    rel="${key#"$PREFIX"/}"
    out="$DEST/$rel"
    if [ ! -f "$out" ]; then
        missing=$((missing + 1))
        [ "$missing" -le 8 ] && echo "MISSING $rel" >&2
    else
        got=$(stat -c %s "$out")
        if [ "$got" != "$bytes" ]; then
            short=$((short + 1))
            [ "$short" -le 8 ] && echo "SHORT   $rel: $got of $bytes bytes" >&2
        fi
    fi
done < "$LIST"

echo "missing  $missing"
echo "short    $short"
if [ "$missing" -ne 0 ] || [ "$short" -ne 0 ]; then
    echo "VERIFY FAILED: $n objects listed, $missing absent, $short truncated. Re-run to resume;" >&2
    echo "a present non-empty file is skipped, so retrying costs only the gap." >&2
    exit 1
fi
echo "verified: all $n objects present locally at the listed size"
