#!/bin/bash
# usage: worker.sh k   (takes job lines with index mod 2 == k); resumable: skips finished chunks
cd "$(dirname "$0")"
i=0
while read fr mode h c; do
  i=$((i+1)); [ $((i%2)) -eq $1 ] || continue
  o=out/${fr}_m${mode}_h${h}_c${c}.txt
  [ -f $o ] && continue
  seed=$(( $(echo -n "${fr}_${mode}_${h}" | cksum | cut -d' ' -f1) % 1000000 * 1000 + c + 1 ))
  ./tp_sim frames/${fr}.txt 250000 $seed $h $mode $o
done < jobs.txt
echo worker $1 done >> worker.log
