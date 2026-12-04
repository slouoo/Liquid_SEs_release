#!/usr/bin/env bash
# Original: 01b_fetch_priority.sh. Role: fetch loyfer atlas priority.
# Fetch a chosen subset of GSE186458 hg19 .beta files ahead of the full pass (01_), so the
# cfDNA background can be built before the whole atlas has arrived. Same download routine
# and the same skip-if-complete rule, so 01_ will later skip whatever this one finished.
#
# Usage: 03_fetch_loyfer_atlas_priority.sh <list_file> [n_parallel_files]
set -uo pipefail
ROOT=~/Liquid_SEs
cd "$ROOT"
DEST=$ROOT/data/atlas/beta_hg19
PGET="$(dirname "$0")/01_download_parallel_helper.sh"
LIST=$1
NPAR=${2:-2}
SIZE=56434896
mkdir -p "$DEST"
echo "$(wc -l < "$LIST") files in $LIST"

fetch_one() {
  name=$1
  out=$DEST/$name
  if [ -f "$out" ] && [ "$(stat -c%s "$out")" = "$SIZE" ]; then
    echo "skip $name"; return 0
  fi
  gsm=${name%%_*}
  url="https://ftp.ncbi.nlm.nih.gov/geo/samples/${gsm:0:${#gsm}-3}nnn/${gsm}/suppl/${name}"
  for try in 1 2 3; do
    if bash "$PGET" "$url" "$out.prio" 12 >/dev/null 2>&1 && \
       [ "$(stat -c%s "$out.prio")" = "$SIZE" ]; then
      mv "$out.prio" "$out"; echo "ok $name"; return 0
    fi
    sleep 30
  done
  echo "FAILED $name"; return 1
}
export -f fetch_one
export DEST PGET SIZE
xargs -a "$LIST" -P "$NPAR" -I{} bash -c 'fetch_one "$@"' _ {}
echo "done: $(grep -c . "$LIST") listed"
