"""k-row exact feasibility: rows R with some skeletons fixed; only the R2 conditions among rows in R,
row sums/cells, column injectivity at each x (pi_x injective on R), row-pure (R1).  Necessary condition [proved]."""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from run import *
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
K = read_Ks(KF)[0]
X = range(1, p)

def cnf_rows(R, sks):
    pool = IDPool(); cl = []
    V = lambda x, a, j: pool.id(('P', x, a, j))
    def eq(lits, n):
        cl.extend(CardEnc.equals(lits=lits, bound=n, vpool=pool, encoding=EncType.seqcounter).clauses)
    for a in R:
        for x in X: eq([V(x, a, j) for j in range(17) if K[a][j]], 1)
        for j in range(17):
            if K[a][j]: eq([V(x, a, j) for x in X], K[a][j])
    for x in X:
        for j in range(17):
            rr = [a for a in R if K[a][j]]
            for u in range(len(rr)):
                for w in range(u + 1, len(rr)):
                    cl.append([-V(x, rr[u], j), -V(x, rr[w], j)])
    for a in R:
        for b in R:
            if a > b: continue
            for d in (range(1, (p - 1) // 2 + 1) if a == b else X):
                W = []
                for x in X:
                    y = (x + d) % p
                    if y == 0: continue
                    for j in range(17):
                        if K[a][j] and K[b][j] and (a != b or K[a][j] >= 2):
                            w = pool.id(('W', a, b, d, x, j)); W.append(w)
                            cl += [[-w, V(x, a, j)], [-w, V(y, b, j)], [w, -V(x, a, j), -V(y, b, j)]]
                eq(W, 1)
    for a, sk in sks.items():
        for j, xs in sk:
            for x in X: cl.append([V(x, a, j)] if x in xs else [-V(x, a, j)])
    return cl, V, pool

if __name__ == '__main__':
    LA = skeletons(K[12], p, True); LB = skeletons(K[13], p, False)
    LC = skeletons(K[14], p, False)
    for c in sys.argv[1].split(','):
        i, k = map(int, c.split(':'))
        t = time.time(); ok = 0; n = 0
        base, V, pool = cnf_rows([12, 13, 14], {12: LA[i], 13: LB[k]})
        s0 = Solver(name='cadical195', bootstrap_with=base)
        r0 = s0.solve()
        if not r0:
            print(c, 'rows 12,13,14 with only 12,13 fixed: UNSAT', round(time.time() - t, 1)); continue
        for l, skc in enumerate(LC):
            lits = [V(x, 14, j) if x in xs else -V(x, 14, j) for j, xs in skc for x in X]
            n += 1; ok += s0.solve(assumptions=lits)
        print(c, '3-row survivors of row-14 skeletons', ok, '/', n, round(time.time() - t, 1), flush=True)
