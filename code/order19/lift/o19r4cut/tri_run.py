"""full run of the 3-row column-free filter over all kept level-2 cubes of r4#0 with >= 1 (12,13) pairing.
Worker w of W handles cubes idx % W == w, appends 'i:k npairs surv t1/t2/..' to tri_done_w{w}.txt (resumable).
A pairing survives iff its count3 solutions use >= 3 distinct pairs in the 4-column (NOTES sec5, proved necessary).
usage: python -I tri_run.py w W [SAMPLEFILE]"""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
import tri
from run import pairings
w, W = int(sys.argv[1]), int(sys.argv[2])
cubes = []
for f in sorted(x for x in os.listdir(HERE) if x.startswith('r2pair_')):
    for l in open(os.path.join(HERE, f)):
        c, n = l.split()
        if int(n) > 0: cubes.append(c)
if len(sys.argv) > 3:   # optional sample file (one i:k per line)
    S = set(open(sys.argv[3]).read().split()); cubes = [c for c in cubes if c in S]
mine = [c for u, c in enumerate(cubes) if u % W == w]
out = os.path.join(HERE, f'tri_done_w{w}.txt')
done = set(l.split()[0] for l in open(out)) if os.path.exists(out) else set()
for c in mine:
    if c in done: continue
    i, k = map(int, c.split(':')); t0 = time.time()
    prs = pairings(tri.LA[i], tri.LB[k]); A4 = frozenset(dict(tri.LA[i])[4]); B4 = frozenset(dict(tri.LB[k])[5])
    surv = []
    for t, pr in enumerate(prs):
        s4 = set(); tri.count3_raw(A4, B4, pr, False, s4)
        if len(s4) >= 3: surv.append(t)
    with open(out, 'a') as f:
        f.write(f"{c} {len(prs)} {len(surv)} {'/'.join(map(str, surv)) or '-'} {time.time() - t0:.1f}\n")
