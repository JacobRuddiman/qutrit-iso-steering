#!/bin/bash
cd "$(dirname "$0")"
run(){ # frame kappa a N dt seed mode
  key="\"frame\": \"${1//_/ }\", \"kappa\": $2, \"a\": $3, \"N\": $4, \"dt\": $5, \"seed\": $6, \"mode\": \"${7:-lin}\""
  grep -q "$key" tilt_sim.jsonl 2>/dev/null || python3 tilt_sim.py "$@" >> tilt.log 2>&1
}
G=$1
if [ "$G" = A ]; then
 for f in Haar_n=5 ONBsplit10deg Haar_n=4 Pe+trine tetra4 Haar_n=6 ico6; do run $f 1.0 0.4 400000 0.004 1 lin; done
 run Haar_n=5 1.0 0.4 400000 0.004 1 hard; run tetra4 1.0 0.4 400000 0.004 1 hard
 for f in ONBsplit25deg SIC9 Haar_n=7 ONB ONBsplit2deg; do run $f 1.0 0.4 400000 0.004 1 lin; done
else
 run Haar_n=5 1.0 0.4 400000 0.002 3 lin
 run Haar_n=5 0.75 0.375 400000 0.004 1 lin
 run Haar_n=5_s1 1.0 0.4 400000 0.004 2 lin; run Haar_n=6_s2 1.0 0.4 400000 0.004 2 lin; run Haar_n=4_s2 1.0 0.4 400000 0.004 2 lin
 for f in Haar_n=5 ONBsplit10deg Haar_n=4 Pe+trine tetra4; do run $f 1.0 0.4 400000 0.004 2 lin; done
 run ONBsplit10deg 1.0 0.4 400000 0.004 1 hard
fi
