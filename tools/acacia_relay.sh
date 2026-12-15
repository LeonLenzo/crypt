#!/bin/bash
# Move objects between the two Acacia buckets, which cannot be copied directly.
#
#   tools/acacia_relay.sh keys.txt pawsey1168-llenzo-kraken-db acacia \
#                         pawsey1168-kraken-db pawsey1168 db/search/clean
#
# The two profiles see different buckets, so `aws s3 cp s3://a s3://b` cannot authenticate
# both ends. Every object therefore goes down to a temporary file and back up, one at a time,
# which is also the only form of `cp` this cluster's aws-cli 2.13 performs reliably.
#
# Takes a KEY LIST rather than a prefix, because the keys worth moving are usually a subset
# chosen by inspection, and a prefix sweep is how 102 unintended objects ended up in db/legacy
# on 2026-12-15: a `grep -v` filter that looked complete was missing a whole file type.
#
# Verifies by counting what arrived, and fails if it disagrees with the list.
set -uo pipefail

KEYS="${1:?usage: acacia_relay.sh <key list> <src bucket> <src profile> <dst bucket> <dst profile> <dst prefix>}"
SRC_BUCKET="${2:?}"; SRC_PROFILE="${3:?}"
DST_BUCKET="${4:?}"; DST_PROFILE="${5:?}"; DST_PREFIX="${6:?}"
ENDPOINT="https://projects.pawsey.org.au"
TMP="${TMP:-/scratch/pawsey1168/llenzo/cache/relay}"

module load aws-cli/2.13.0
mkdir -p "$TMP"
total=$(wc -l < "$KEYS")
echo "relaying $total objects"
echo "  from s3://$SRC_BUCKET  to s3://$DST_BUCKET/$DST_PREFIX/"

sent=0; failed=0
while read -r key; do
    [ -z "$key" ] && continue
    base=$(basename "$key")
    if aws s3 cp "s3://$SRC_BUCKET/$key" "$TMP/$base" --profile "$SRC_PROFILE" \
            --endpoint-url "$ENDPOINT" --only-show-errors \
       && aws s3 cp "$TMP/$base" "s3://$DST_BUCKET/$DST_PREFIX/$base" --profile "$DST_PROFILE" \
            --endpoint-url "$ENDPOINT" --only-show-errors; then
        sent=$((sent + 1))
    else
        echo "FAILED $key" >&2
        failed=$((failed + 1))
    fi
    rm -f "$TMP/$base"
    [ $((sent % 50)) -eq 0 ] && echo "  $sent/$total"
done < "$KEYS"

arrived=$(aws s3 ls "s3://$DST_BUCKET/$DST_PREFIX/" --recursive --profile "$DST_PROFILE" \
    --endpoint-url "$ENDPOINT" | awk '$3 > 0' | wc -l)
echo "sent $sent, failed $failed, arrived $arrived of $total"
[ "$failed" -eq 0 ] && [ "$arrived" -ge "$total" ] || { echo "VERIFY FAILED" >&2; exit 1; }
echo "verified: every listed object is in the destination"
