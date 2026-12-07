#!/bin/bash
cd "$(dirname "$0")"
for k in 0 1; do pgrep -f "worker.sh $k" >/dev/null || (nohup ./worker.sh $k >/dev/null 2>&1 &); done
pgrep -f "worker_s.sh" >/dev/null || (nohup nice -n 3 ./worker_s.sh >/dev/null 2>&1 &)
pgrep -f "worker_r.sh" >/dev/null || (nohup ./worker_r.sh >/dev/null 2>&1 &)
