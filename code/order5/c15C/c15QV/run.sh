#!/bin/bash
# driver: runs depth-2 chunks one by one (single thread, BelowNormal in dfs.exe), stops before 540 s
cd "$(dirname "$0")"
start=$(date +%s)
for c in $(seq 0 188); do
  [ -f run/done_${c}_$((c+1)).txt ] && continue
  [ $c -le 2 ] && [ -f run/done_0_3.txt ] && continue
  # chunks 3..12 were done as one range
  [ $c -ge 3 ] && [ $c -le 12 ] && [ -f run/done_3_13.txt ] && continue
  now=$(date +%s); rem=$((540 - (now - start)))
  [ $rem -lt 20 ] && break
  ./dfs.exe 9 5 $c $((c+1)) run $rem >> run/log.txt
done
echo "batch end $(date +%T); done chunks: $(ls run/done_* | wc -l)" >> run/log.txt
tail -1 run/log.txt
