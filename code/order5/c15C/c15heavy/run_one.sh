#!/bin/bash
# detached worker for class $1: resumable (l3c skips chunks in run/done_$1.txt); writes res_$1.json at the end. Restart: rerun the same command.
cd "$(dirname "$0")"
k=$1
nch=$(python -c "import sys;l=open('job_$k.txt').readline().split();d=int(l[1]);print(3**(d-min(d,9)))")
./l3c.exe job_$k.txt run/done_$k.txt run/keep_$k > run/l3c_$k.out 2>&1
python summarize.py $k $nch >> run/l3c_$k.out 2>&1
