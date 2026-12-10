"""2-row (r1,r2) problem of Q with the coset constraints forced by the [4,3] rows A,B (Lemma C)."""
import sys, os, itertools, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import _prio; _prio.below_normal()
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
p = 19; Z = range(1, p)
Cc = [set(x * c % p for c in (1, 7, 8, 11, 12, 18)) for x in (1, 2, 4)]
# columns: 0 c1(3,0) 1 c2(3,0) 2 c3(0,3) 3 c4(0,3) 4-6 D(2,2) 7-12 E(1,1)
K = [[3, 3, 0, 0, 2, 2, 2] + [1] * 6, [0, 0, 3, 3, 2, 2, 2] + [1] * 6]
NC = 13
def run(chiA, chiB, extra=True):
    pool = IDPool(); cl = []
    V = lambda r, x, j: pool.id((r, x, j))
    for r in range(2):
        for x in Z:
            cl += CardEnc.equals([V(r, x, j) for j in range(NC) if K[r][j]], 1, vpool=pool, encoding=EncType.pairwise).clauses
            for j in range(NC):
                if not K[r][j]: cl.append([-V(r, x, j)])
        for j in range(NC):
            if K[r][j]: cl += CardEnc.equals([V(r, x, j) for x in Z], K[r][j], vpool=pool, encoding=EncType.seqcounter).clauses
    def amo(a, b):
        for d in range(p):
            if a == b and d == 0: continue
            ts = []
            for x in Z:
                y = (x + d) % p
                if y == 0: continue
                t = pool.id(('t', a, b, x, d)); ts.append(t)
                for j in range(NC):
                    if K[a][j] and K[b][j]: cl.append([-V(a, x, j), -V(b, y, j), t])
            cl.extend(CardEnc.atmost(ts, 1, vpool=pool, encoding=EncType.seqcounter).clauses)
    amo(0, 0); amo(1, 1); amo(0, 1)
    def forbid_diff(r, j, Dset):   # no difference of the cell (r,j) lies in Dset
        for x in Z:
            for d in Dset:
                y = (x + d) % p
                if y and x < y or (y and d in Dset and (p - d) % p in Dset and x < y): pass
                if y: cl.append([-V(r, x, j), -V(r, y, j)])
    chiA, chiB = Cc[chiA], Cc[chiB]
    others = set(Z) - chiA - chiB
    forbid_diff(0, 1, set(Z) - chiB)          # Delta(U3') = chi_B
    forbid_diff(1, 2, set(Z) - chiA)          # Delta(V3) = chi_A
    forbid_diff(0, 0, chiA | chiB)            # Delta(U3) avoids chi_A, chi_B
    forbid_diff(1, 3, chiA | chiB)
    s = Solver(name='cadical195', bootstrap_with=cl); t = time.time(); r = s.solve()
    sol = None
    if r:
        m = set(l for l in s.get_model() if l > 0)
        sol = [[sorted(x for x in Z if V(rr, x, j) in m) for j in range(NC)] for rr in range(2)]
    return r, round(time.time() - t, 1), sol
for a, b in ((0, 0), (0, 1), (0, 2)):
    print(a, b, run(a, b), flush=True)
