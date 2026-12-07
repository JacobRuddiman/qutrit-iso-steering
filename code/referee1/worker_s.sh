#!/bin/bash
# smoothed-chain runs (referee's repaired construction): tetra4, eps^2 = 0.01 and 0.001, 1e6 particles each; resumable
cd "$(dirname "$0")"
for c in 0 1 2 3 4 5 6 7; do
  for e in E2:0.01 E3:0.001; do
    tag=${e%%:*}; eps=${e##*:}
    o=out/tetra4${tag}_m0_h0.1_c${c}.txt
    [ -f $o ] && continue
    ./tp_sim2 frames/tetra4${tag}.txt 125000 $((880000+c*10+${#eps})) 0.1 0 $o $eps
  done
done
