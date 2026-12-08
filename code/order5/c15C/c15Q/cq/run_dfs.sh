#!/bin/bash
# resumable DFS driver: chunks of 5000 depth-5 classes; done-record cq/run/done_<a>.txt; stops after ~540 s
cd "$(dirname "$0")/.."
t0=$(date +%s); N=153101; CH=5000
for ((a=0;a<N;a+=CH)); do
  b=$((a+CH)); [ -f cq/run/done_$a.txt ] && continue
  [ $(( $(date +%s)-t0 )) -gt 510 ] && { echo "stop (time) at $a"; exit 2; }
  rm -f cq/run/leaves_$a.txt
  ./cq/oqbfs.exe dfs cq/c_lev5.txt $a $b cq/run/leaves_$a.txt cq/run/done_$a.tmp > /dev/null && mv cq/run/done_$a.tmp cq/run/done_$a.txt
done
echo ALLDONE
