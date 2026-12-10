"""check of the first-moment identity (NOTES sec 5) on SAT-found 3-row star solutions of r4#0 (rows 12, 13, 14):
delta_u = y_g - x_g (pair in the 4-column g = 10 of row 14) == (w5 - x5) - (w4 - y4)  (mod 19)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cfpy, planted
from pysat.solvers import Solver
K, _ = cfpy.getK('0'); A, B, r = 12, 13, 14; p = 19; X = range(1, p)
cl, V = planted.cnf_star(K, A, B, [r]); s = Solver(name='cadical195', bootstrap_with=cl)
for it in range(int(sys.argv[1])):
    if not s.solve(): print('UNSAT'); break
    m = set(l for l in s.get_model() if l > 0)
    S = {(a, j): [x for x in X if V(x, a, j) in m] for a in (A, B, r) for j in range(17) if K[a][j]}
    xg, yg = S[(A, 10)][0], S[(B, 10)][0]; w4, w5 = S[(r, 4)][0], S[(r, 5)][0]; x5, y4 = S[(A, 5)][0], S[(B, 4)][0]
    lhs, rhs = (yg - xg) % p, ((w5 - x5) - (w4 - y4)) % p
    print(it, 'delta_u', lhs, 'rhs', rhs, 'OK' if lhs == rhs else 'FAIL', flush=True)
    s.add_clause([-V(x, a, j) for (a, j), xs in S.items() for x in xs])
