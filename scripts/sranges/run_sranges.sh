#!/bin/bash
# Run the sRanges XML files of scripts/sranges/make_xml.R, two independent runs (seeds 101 and 102) per dataset,
# largest datasets first. Finished runs (with "Done!" in their screen output) are skipped.
# BEAST 2.7.7 with the packages SA, MM, BEASTLabs, BEAST_CLASSIC and SRanges v0.1.3
#
# Run from the project root:
#   bash scripts/sranges/run_sranges.sh <parallel runs, default 24>

par="${1:-24}"
beast="$HOME/beast2_7/beast/bin/beast"
out=output/sranges
mkdir -p "$out/screen"
jobs=$(for x in $(ls -S scripts/sranges/xml/*.xml); do for seed in 101 102; do echo "$x $seed"; done; done)
echo "$jobs" | xargs -P "$par" -L 1 bash -c '
  x="$0"; seed="$1"; id=$(basename "$x" .xml); scr="'"$out"'/screen/${id}_${seed}.txt"
  if grep -q "Done!" "$scr" 2>/dev/null; then exit 0; fi
  start=$(date +%s)
  "'"$beast"'" -threads 1 -seed "$seed" -overwrite -statefile "'"$out"'/screen/${id}_${seed}.state" "$x" > "$scr" 2>&1
  echo -e "${id}\t${seed}\t$?\t$(( $(date +%s) - start ))" >> "'"$out"'/run_times.tsv"
'
echo finished
grep -L "Done!" $out/screen/*.txt
