"""independent per-column-10-pair check: for random (cube, pairing, pair-in-col-10) units, count3 restricted to that
pair (only=) vs the independent 3-row SAT model with rows 12,13 fixed (multirow.cnf_rows).  usage: N seed"""
import sys, os, time, random, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import multirow, tri
from run import pairings, p
from pysat.solvers import Solver
K = multirow.K; X = range(1, p)
cl, V, pool = multirow.cnf_rows([12, 13, 14], {})
s = Solver(name='cadical195', bootstrap_with=cl)
T = [0, 1, 2, 3, 6, 7, 12, 14, 16]
N, seed = int(sys.argv[1]), int(sys.argv[2]); rnd = random.Random(seed)
cubes = []
for f in sorted(x for x in os.listdir(HERE) if x.startswith('r2pair_')):
    for l in open(os.path.join(HERE, f)):
        c, n = l.split()
        if int(n) > 0: cubes.append(c)
units = []
if len(sys.argv) > 3:
    units = [(l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(sys.argv[3]) if l.strip()]
    N = len(units)
else:
    i, k = 4, 721; units += [('4:721', 14, u) for u in range(10)]
while len(units) < N:
    c = rnd.choice(cubes); i, k = map(int, c.split(':')); prs = pairings(tri.LA[i], tri.LB[k])
    units.append((c, rnd.randrange(len(prs)), rnd.randrange(10)))
agree = pos = 0
for c, t, u in units:
    i, k = map(int, c.split(':')); y4, x5, phi = pairings(tri.LA[i], tri.LB[k])[t]
    c3 = tri.count3_raw(frozenset(dict(tri.LA[i])[4]), frozenset(dict(tri.LB[k])[5]), (y4, x5, phi), True, None, phi[u]) > 0
    f12 = {x: j for j, xs in tri.LA[i] for x in xs}; f13 = {x: j for j, xs in tri.LB[k] for x in xs}
    f12[x5] = 5; f13[y4] = 4; f12[phi[u][0]] = 10; f13[phi[u][1]] = 10
    for (x, y), cc in zip([q for v, q in enumerate(phi) if v != u], T): f12[x] = cc; f13[y] = cc
    sat = s.solve(assumptions=[V(x, a, j) if f[x] == j else -V(x, a, j) for a, f in ((12, f12), (13, f13)) for x in X for j in range(17) if K[a][j]])
    agree += sat == c3; pos += sat
    if sat != c3: print('DISAGREE', c, t, u, c3, sat, flush=True)
print(json.dumps(dict(units=len(units), agree=agree, sat_positive=pos)), flush=True)
