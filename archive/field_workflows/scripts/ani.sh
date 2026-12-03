#!/bin/bash
set -euo pipefail

ref="MB1860.fa.sketch/MB1860.fa.sketch"   # the reference sketch FILE inside the dir
out="MB1860_vs_MDACC_CRE.tsv"
tmp="__skani_tmp.tsv"
first=1
rm -f "$out" "$tmp"

for qdir in *.fa.sketch; do
  q="$qdir/$(basename "$qdir")"   # inner file, e.g. MB2617_consensus_assembly.fa.sketch/MB2617_consensus_assembly.fa.sketch

  # skip reference
  [[ "$q" == "$ref" ]] && continue

  echo "▶ skani dist $ref vs $q"
  skani dist "$ref" "$q" -o "$tmp"

  if (( first )); then
    mv "$tmp" "$out"      # keep header from the first run
    first=0
  else
    tail -n +2 "$tmp" >> "$out"   # append without header
    rm -f "$tmp"
  fi
done

echo "✅ All results combined into $out"
