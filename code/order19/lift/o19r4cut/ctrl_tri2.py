"""independent check of count3 (NOTES sec5): for (cube, pairing) rows 12,13 are fixed completely (pairs placed in the
shared columns, trying each of the 10 pairs in column 10; the other 9 shared columns are symmetric for rows 12-14),
row 14 is left free in an independent 3-row SAT model (multirow.cnf_rows).  count3 > 0  <=>  some placement SAT."""
import sys, os, time, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import multirow, tri
from run import pairings, p
from pysat.solvers import Solver
K = multirow.K; X = range(1, p)
cl, V, pool = multirow.cnf_rows([12, 13, 14], {})
s = Solver(name='cadical195', bootstrap_with=cl)
T = [0, 1, 2, 3, 6, 7, 12, 14, 16]
agree = 0; n = 0; pos = 0
rnd = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
cubes = sys.argv[1].split(',')
t0 = time.time()
for c in cubes:
    i, k = map(int, c.split(':'))
    prs = pairings(tri.LA[i], tri.LB[k])
    sel = [prs[int(u)] for u in sys.argv[3].split('/')] if len(sys.argv) > 3 else rnd.sample(prs, min(len(prs), 6))
    for pr in sel:
        y4, x5, phi = pr
        c3 = tri.count3(i, k, pr, first=True) > 0
        sat = False
        for c10 in range(10):
            f12 = {x: j for j, xs in tri.LA[i] for x in xs}; f13 = {x: j for j, xs in tri.LB[k] for x in xs}
            f12[x5] = 5; f13[y4] = 4
            rest = [q for u, q in enumerate(phi) if u != c10]
            f12[phi[c10][0]] = 10; f13[phi[c10][1]] = 10
            for (x, y), cc in zip(rest, T): f12[x] = cc; f13[y] = cc
            units = [V(x, a, j) if f[x] == j else -V(x, a, j) for a, f in ((12, f12), (13, f13)) for x in X for j in range(17) if K[a][j]]
            if s.solve(assumptions=units): sat = True; break
        n += 1; agree += (sat == c3); pos += sat
        print(c, pr[:2], 'count3>0', c3, 'SAT', sat, round(time.time() - t0, 1), flush=True)
print('agree', agree, '/', n, 'positives', pos)
