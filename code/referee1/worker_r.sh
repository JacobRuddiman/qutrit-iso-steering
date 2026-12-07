#!/bin/bash
# reverse-order helper over the same job list (same seeds, skips finished chunks)
cd "$(dirname "$0")"
tac jobs.txt | while read fr mode h c; do
  o=out/${fr}_m${mode}_h${h}_c${c}.txt
  [ -f $o ] && continue
  case "$fr$h" in tetra40.0125|haar40.0125) [ $c -ge 10 ] && continue;; esac
  seed=$(( $(echo -n "${fr}_${mode}_${h}" | cksum | cut -d' ' -f1) % 1000000 * 1000 + c + 1 ))
  [ -f $o ] || ./tp_sim frames/${fr}.txt 250000 $seed $h $mode $o
done
