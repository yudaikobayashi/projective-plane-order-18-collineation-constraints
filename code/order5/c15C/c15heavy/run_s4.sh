#!/bin/bash
# detached stage 4 for classes in $@: s4det (resumable jsonl) -> mkalive -> crith (resumable jsonl). Restart: rerun.
cd "$(dirname "$0")"
for k in "$@"; do
  python s4det.py $k >> run/s4_$k.out 2>&1 || { echo FAIL s4det $k >> run/s4_$k.out; continue; }
  python mkalive.py $k >> run/s4_$k.out 2>&1
  python crith.py $k >> run/crit_$k.out 2>&1 || echo FAIL crith $k >> run/crit_$k.out
done
echo "stage4 end $(date +%T)" >> run/s4_end.txt
