#!/usr/bin/env bash
# Original: pget.sh. Role: download parallel helper.
# Parallel range download. NCBI gives this machine ~50 KB/s per connection but several
# hundred in aggregate, so a single curl is the wrong tool for a 56 MB file.
#
# Usage: 01_download_parallel_helper.sh <url> <outfile> [n_parts]
set -uo pipefail
URL=$1; OUT=$2; N=${3:-8}
SIZE=$(curl -sSI "$URL" | awk 'BEGIN{IGNORECASE=1}/^content-length:/{gsub(/\r/,"");print $2}' | tail -1)
[ -z "$SIZE" ] && { echo "no content-length for $URL"; exit 1; }
CHUNK=$(( (SIZE + N - 1) / N ))
TMP=$(mktemp -d)
for i in $(seq 0 $((N-1))); do
  s=$(( i * CHUNK )); e=$(( s + CHUNK - 1 )); [ $e -ge $SIZE ] && e=$((SIZE-1))
  ( for try in 1 2 3 4 5; do
      curl -sS --max-time 900 -r "$s-$e" -o "$TMP/part_$i" "$URL" && \
      [ "$(stat -c%s "$TMP/part_$i" 2>/dev/null)" = "$((e-s+1))" ] && break
      sleep 5
    done ) &
done
wait
cat $(for i in $(seq 0 $((N-1))); do echo "$TMP/part_$i"; done) > "$OUT"
got=$(stat -c%s "$OUT")
rm -rf "$TMP"
[ "$got" = "$SIZE" ] && echo "OK $OUT $got bytes" || { echo "SHORT $OUT $got/$SIZE"; exit 1; }
