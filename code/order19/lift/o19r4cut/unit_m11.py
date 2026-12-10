"""soundness test of add_m11 on the pair (12,13): random R2-valid full 2-row assignments (from pairings) as units
+ only the m11 clauses for (12,13) must be SAT; and a deliberately broken assignment (two pairs swapped) must be UNSAT
for some trial (sensitivity)."""
import sys, os, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run
from run import *
from pysat.solvers import Solver
sys.path.insert(0, os.path.join(HERE, '..', 'o19Ksat')); from gen import CNF
K = read_Ks(KF)[0]; LA = skeletons(K[RA], p, True); LB = skeletons(K[RB], p, False)
rnd = random.Random(3); ok = 0; sens = 0
for c in ['37:7', '16:588', '52:161', '0:138']:
    i, k = map(int, c.split(':')); prs = pairings(LA[i], LB[k])
    F = CNF(); P = {}
    for x in range(1, p):
        for a in (12, 13):
            for j in range(17):
                if K[a][j]: P[x, a, j] = F.new()
    add_m11(F, P, K, rows=(12, 13))
    for trial in range(10):
        y4, x5, phi = prs[rnd.randrange(len(prs))]
        cols = list(SHARED); rnd.shuffle(cols)
        f12 = {x: j for j, xs in LA[i] for x in xs}; f13 = {x: j for j, xs in LB[k] for x in xs}
        f12[x5] = 5; f13[y4] = 4
        for (x, y), cc in zip(phi, cols): f12[x] = cc; f13[y] = cc
        units = [[v if (f12 if a == 12 else f13)[x] == j else -v] for (x, a, j), v in P.items()]
        ok += Solver(name='cadical195', bootstrap_with=F.cl + units).solve()
        # broken: swap row-13 labels of two shared columns -> differences change, R2 likely violated
        (x1, y1), (x2, y2) = phi[0], phi[1]
        g13 = dict(f13); g13[y1], g13[y2] = f13[y2], f13[y1]
        d = sorted((y - x) % p for x in f12 for y in g13 if f12[x] == g13[y] and K[12][f12[x]] == 1 and K[13][f12[x]] == 1)
        units = [[v if (f12 if a == 12 else g13)[x] == j else -v] for (x, a, j), v in P.items()]
        r = Solver(name='cadical195', bootstrap_with=F.cl + units).solve()
        sens += (not r) == (len(set(d)) < len(d))
print('valid assignments SAT:', ok, '/ 40;  broken ones decided consistently with direct difference check:', sens, '/ 40')
