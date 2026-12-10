#!/bin/sh
cd "$(dirname "$0")"
for ab in "0 1" "2 5" "3 9" "4 11" "6 13" "7 14" "1 8" "10 12"; do
  set -- $ab
  rows=$(python -c "print(','.join(str(r) for r in range(15) if r not in ($1,$2)))")
  python -I twin.py $1 $2 $rows
done
