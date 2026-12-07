#!/usr/bin/env bash
# KOfam false-negative check for the cyanobacterial MAGs (30 Nov 2026).
#
# Why: KOfam scored assimilatory nitrate reduction (M00531) as 1/2 steps in the Cyanobiaceae and
# JAAUUE01 MAGs because it does not call the nitrate reductase NarB (K00367). This made the
# module look "heterotrophic" in M_134/M_135 in Fig 3E, so the M00531 row was dropped from the
# figure (figures.py). The same check confirms that JAAUUE01 genuinely lacks BioB and BioD, so
# the biotin example in the text stands. Nothing in the metrics or figures is computed from this
# check; it only decides which KOfam calls are trusted in the text.
#
# Queries: Synechococcus elongatus PCC 7942 (taxid 1140) proteins from UniProt, frozen here:
#   query_narB_nirA_PCC7942.faa  (gene:narB OR gene:nirA)
#   query_bio_PCC7942.faa        (gene:bioA/B/D/F/W/U)
# Usage: run_check.sh <cyanosphere_88_enrichment_MAGs.fasta.tar.gz> <bin dir with prodigal, makeblastdb, blastp>
# Output: ../../data/kofam_false_negative_check.tsv
set -euo pipefail
TAR=$1; BIN=$2
HERE=$(cd "$(dirname "$0")" && pwd); OUT=$HERE/../../data/kofam_false_negative_check.tsv
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
MAGS="WH_5701 MW101C3_sp002252635 Cyanobium_sp016882315 JAAUUE01_sp020692245 Microcoleus_sp012035135 Pseudanabaena_biceps"
tar xzf "$TAR" -C "$W" $(tar tzf "$TAR" | grep -E "$(echo $MAGS | tr ' ' '|')")
printf "mag\tquery\tpident\taln_len\tquery_len\tsubject_len\tbitscore\n" > "$OUT"
for n in $MAGS; do
  f=$(find "$W" -name "$n*.fasta" | head -1)
  "$BIN"/prodigal -q -p meta -i "$f" -a "$W/$n.faa" -o /dev/null
  "$BIN"/makeblastdb -in "$W/$n.faa" -dbtype prot -out "$W/db_$n" >/dev/null
  for q in "$HERE"/query_*.faa; do
    "$BIN"/blastp -query "$q" -db "$W/db_$n" -evalue 1e-10 -max_target_seqs 1 \
      -outfmt "6 qseqid pident length qlen slen bitscore" 2>/dev/null |
      awk -v n=$n 'BEGIN{OFS="\t"} {split($1,a,"|"); if(!s[a[3]]++) print n,a[3],$2,$3,$4,$5,$6}' >> "$OUT"
  done
done
echo "wrote $OUT"
