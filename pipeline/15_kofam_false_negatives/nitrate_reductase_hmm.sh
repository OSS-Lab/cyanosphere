#!/usr/bin/env bash
# Score every one of the 88 MAGs with the KOfam HMMs for assimilatory nitrate reductase (K00367 NarB,
# K00372 NasA) and ferredoxin-nitrite reductase (K00366 NirA), and write the per-MAG best scores.
# make_corrections.py then turns these scores into data/kofam_corrections.tsv.
#
# Usage: nitrate_reductase_hmm.sh <cyanosphere_88_enrichment_MAGs.fasta.tar.gz> <Kofam.hmm> <bin dir: prodigal, hmmsearch>
# KOfam: the anvi'o KEGG snapshot (anvi-setup-kegg-data); thresholds are read from ko_list.txt next to HMMs/.
set -euo pipefail
TAR=$1; KOFAM=$2; BIN=$3
HERE=$(cd "$(dirname "$0")" && pwd); OUT=$HERE/../../data/kofam_nitrate_hmm_scores.tsv
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
mkdir -p "$W/mags" "$W/faa"; tar xzf "$TAR" -C "$W/mags"
find "$W/mags" -name "*.fa*" | while read -r f; do
  n=$(basename "$f"); n=${n%%.fa*}
  "$BIN"/prodigal -q -p single -i "$f" -a "$W/faa/$n.faa" -o /dev/null 2>/dev/null ||
    "$BIN"/prodigal -q -p meta -i "$f" -a "$W/faa/$n.faa" -o /dev/null
  sed -e "s/^>/>${n}__/" -e 's/\*$//' "$W/faa/$n.faa" >> "$W/all.faa"
done
printf "mag\tKO\tgene\tfull_score\tdomain_score\n" > "$OUT"
for k in K00367 K00372 K00366; do
  n=$(grep -n "^NAME  $k$" "$KOFAM" | cut -d: -f1)
  awk -v s=$((n-1)) 'NR>=s{print} NR>s && /^\/\//{exit}' "$KOFAM" > "$W/$k.hmm"
  "$BIN"/hmmsearch --cpu 4 --tblout "$W/$k.tbl" -E 1e-20 "$W/$k.hmm" "$W/all.faa" > /dev/null
  grep -v "^#" "$W/$k.tbl" | awk -v k=$k 'BEGIN{OFS="\t"} {split($1,a,"__"); print a[1],k,a[2],$6,$9}' >> "$OUT"
done
echo "wrote $OUT"
