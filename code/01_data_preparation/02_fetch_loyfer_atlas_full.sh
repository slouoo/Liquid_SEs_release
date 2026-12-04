#!/usr/bin/env bash
# Original: 01_fetch_atlas.sh. Role: fetch loyfer atlas full.
# Download every hg19 .beta file of GSE186458 (Loyfer et al. 2023 Nature methylation atlas):
# the sorted cell-type WGBS samples plus the healthy-donor cfDNA and matched WBC samples
# (CNVS-NORM-*). Each .beta is a flat array of 28,217,448 (methylated, total) uint8 pairs
# over hg19 CpGs, 56,434,896 bytes.
#
# Files are kept whole so any CpG set (the 38,431 Liquid EcoTyper features, all 450K probes,
# MHB regions) can be extracted later without downloading again.
#
# NCBI serves this machine ~50 KB/s per connection, so each file is fetched in 12 byte
# ranges (01_download_parallel_helper.sh) and three files run at once. Complete files (right size) are skipped, so
# the script can simply be rerun after an interruption.
#
# Usage: 02_fetch_loyfer_atlas_full.sh [n_parallel_files]
set -uo pipefail
ROOT=~/Liquid_SEs
DEST=$ROOT/data/atlas/beta_hg19
LIST=$ROOT/data/atlas/GSE186458_filelist.txt
PGET="$(dirname "$0")/01_download_parallel_helper.sh"
NPAR=${1:-3}
SIZE=56434896
mkdir -p "$DEST"

awk -F'\t' '$1=="File" && $5=="BETA" && $2 !~ /hg38/ {print $2}' "$LIST" | sort -u > "$DEST/../wanted_beta.txt"
echo "$(wc -l < "$DEST/../wanted_beta.txt") hg19 .beta files listed"

fetch_one() {
  name=$1
  out=$DEST/$name
  if [ -f "$out" ] && [ "$(stat -c%s "$out")" = "$SIZE" ]; then
    echo "skip $name"; return 0
  fi
  gsm=${name%%_*}
  url="https://ftp.ncbi.nlm.nih.gov/geo/samples/${gsm:0:${#gsm}-3}nnn/${gsm}/suppl/${name}"
  for try in 1 2 3; do
    if bash "$PGET" "$url" "$out.part" 12 >/dev/null 2>&1 && \
       [ "$(stat -c%s "$out.part")" = "$SIZE" ]; then
      mv "$out.part" "$out"; echo "ok $name"; return 0
    fi
    sleep 30
  done
  echo "FAILED $name"; return 1
}
export -f fetch_one
export DEST PGET SIZE
xargs -a "$DEST/../wanted_beta.txt" -P "$NPAR" -I{} bash -c 'fetch_one "$@"' _ {}

n_ok=$(find "$DEST" -name '*.beta' -size ${SIZE}c | wc -l)
echo "complete files: $n_ok of $(wc -l < "$DEST/../wanted_beta.txt")"
