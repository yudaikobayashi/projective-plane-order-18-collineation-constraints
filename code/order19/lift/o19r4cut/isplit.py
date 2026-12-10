"""incremental split of one cube over the (12,13) pairings: one CaDiCaL (pysat cadical195) instance, solve under
assumption z_t for each pairing t (learnt clauses kept).  usage: isplit.py i:k variants T"""
import sys, os, time, json, threading
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from run import *
import _prio
from pysat.solvers import Solver
_prio.below_normal()
c, v, T = sys.argv[1], set(sys.argv[2].split(',')), float(sys.argv[3])
i, k = map(int, c.split(':'))
K = read_Ks(KF)[0]; LA = skeletons(K[RA], p, True); LB = skeletons(K[RB], p, False)
F, P = build_cube(K, p, RA, LA[i], RB, LB[k], None)
if 'ord' in v: add_ord(F, P)
prs = pairings(LA[i], LB[k])
zs = add_pair(F, P, prs)
if 'cpure' in v: add_cpure(F, P, K)
if 'm11' in v: add_m11(F, P, K)
t0 = time.time()
s = Solver(name='cadical195', bootstrap_with=F.cl)
res = []; per = []
for z in zs:
    left = T - (time.time() - t0)
    if left <= 0: res.append('TO'); break
    tm = threading.Timer(left, lambda: s.interrupt()); tm.start()
    t1 = time.time(); r = s.solve_limited(assumptions=[z], expect_interrupt=True); tm.cancel()
    res.append(r); per.append(round(time.time() - t1, 1))
    if r: break
print(json.dumps(dict(i=i, k=k, v=sorted(v), n=len(zs), res=[str(r) for r in res][-3:], done=len(res), sec=round(time.time() - t0, 1), per=per)), flush=True)
