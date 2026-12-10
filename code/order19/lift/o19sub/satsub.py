"""SAT (pysat CaDiCaL 1.9.5) on the full lift of a row sub-configuration (subcnf.cnf_full), with the multiplier normalisation
label 1 of row 0 in its first largest cell (same normalisation as sub.c).  usage: python -I satsub.py ROW,ROW,... [timeout_s]"""
import sys, os, time, threading
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import subcnf
from pysat.solvers import Solver
def run(rows, tlim=None, sym=True):
    K = [list(map(int, r)) for r in rows]
    cl, V, _ = subcnf.cnf_full(K, list(range(len(K))))
    if sym:
        j0 = max(range(len(K[0])), key=lambda j: (K[0][j], -j))
        G0 = [j for j in range(len(K[0])) if all(K[a][j] == K[a][j0] for a in range(len(K)))]
        cl.append([V(1, 0, j) for j in G0])   # multiplier: 1 in S_{0,j0}; column sorting keeps it inside the group of j0
        if K[0][j0] == 1: raise SystemExit('row 0 has no big cell')
        cl += subcnf.colsym_clauses(K, list(range(len(K))), V)
    s = Solver(name='cadical195', bootstrap_with=cl); t0 = time.time()
    if tlim:
        tm = threading.Timer(tlim, lambda: s.interrupt()); tm.start()
        r = s.solve_limited(expect_interrupt=True); tm.cancel()
    else: r = s.solve()
    return r, time.time() - t0
if __name__ == '__main__':
    r, t = run(sys.argv[1].split(','), float(sys.argv[2]) if len(sys.argv) > 2 else None)
    print({True: 'SAT', False: 'UNSAT', None: 'UNKNOWN'}[r], round(t, 1))
