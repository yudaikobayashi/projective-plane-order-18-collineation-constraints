#!/bin/bash
# worker: layers 2-3 for each of the 87 level-1 classes; claim with mkdir lock, done = cq/l3/res_<k>.json. Resumable: rerun (remove stale lock_ dirs first).
cd "$(dirname "$0")/.."
for ((k=0;k<87;k++)); do
  [ -f cq/l3/res_$k.json ] && continue
  mkdir cq/l3/lock_$k 2>/dev/null || continue
  python lift2_one.py $k >> cq/l3/log_$k.txt 2>&1
  rmdir cq/l3/lock_$k
done
echo ALLDONE
