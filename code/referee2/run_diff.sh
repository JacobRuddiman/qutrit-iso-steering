#!/bin/bash
cd "$(dirname "$0")"
( for f in tetra4 split1deg haar6_s11 ONB; do python3 diff_sim.py $f 0.02 ok 10 200000; done
  python3 diff_sim.py split1deg 0.02 stuck 3 200000
  python3 diff_sim.py tetra4 0.02 stuck 3 200000
  python3 diff_sim.py SIC9 0.04 ok 5 200000
  for f in tetra4 split1deg haar6_s11; do python3 diff_sim.py $f 0.01 ok 10 200000; done
  echo ALLDONE ) > qd.log 2>&1
