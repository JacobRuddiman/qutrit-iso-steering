#!/bin/bash
# resumable queue: rerun after a machine restart
cd "$(dirname "$0")"
q1() {
for f in ONB tetra4 split1deg haar6_s11 SIC9; do python3 pdmp_sim.py $f 0.5 ok 50 200000; done
for f in tetra4 haar6_s11; do for m in hard rate plane; do python3 pdmp_sim.py $f 0.5 $m 10 200000; done; done
for f in MUB12 haar4_s3 clusters3x4_1e-3 unequal8; do python3 pdmp_sim.py $f 0.5 ok 15 200000; done
}
q2() {
for f in ONB tetra4 split1deg haar6_s11 SIC9; do python3 pdmp_sim.py $f 0.05 ok 40 200000; done
for f in tetra4 split1deg; do python3 pdmp_sim.py $f 0.01 ok 15 200000; done
python3 pdmp_sim.py split1deg 0.05 plane 5 200000
python3 pdmp_sim.py ONB 0.05 rate 10 200000
}
q1 > q1.log 2>&1 &
q2 > q2.log 2>&1 &
wait
echo ALLDONE >> q1.log
