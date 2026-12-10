"""First pass (C, cf2.exe from o19r4cut2, star filter with rows 0,1) over ALL cubes of the 4-row sub-configuration given by
sub4.json key index KEYIDX: A = row 2, B = row 3 ([3,3,3] x [3,3,3], canonical A under multipliers x all B: 4912 x 88320).
W workers, resumable (cf2 'cubes' mode skips cube ids already in its output), BelowNormal.
usage: python -I q4aqueue.py KEYIDX A B ROWS W TAG"""
import sys, os, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE); import _prio; _prio.below_normal()
import mkK
ki, A, B, rows, W, tag = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6]
key = list(json.load(open(os.path.join(HERE, 'sub4.json'))))[ki]
KS = mkK.fakeK(mkK.rows_of(key))
CF = os.path.join(HERE, 'cf_q.exe')
procs = [subprocess.Popen([CF, KS, A, B, 'cubes', os.path.join(HERE, 'runs', f'{tag}_w{w}.txt'), str(W), str(w), 'rows=' + rows, 'nodelim=3000000'],
                          stderr=open(os.path.join(HERE, 'logs', f'{tag}_w{w}.err'), 'w')) for w in range(W)]
for q in procs: q.wait()
open(os.path.join(HERE, 'runs', 'done.txt'), 'a').write(f'{tag} key={ki} A={A} B={B} rows={rows}\n')
