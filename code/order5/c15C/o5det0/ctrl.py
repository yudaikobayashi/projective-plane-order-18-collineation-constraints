# o5det0 positive control: build F with (F1) and corank(Y) = 1 by random symbol swaps from the conjQ code (rank 21),
# then run the exact signed-clique test on A = Y Y^T and check that the true 13 partitions form a clique.
import sys, json, time, itertools
sys.path.insert(0, ".."); import _prio; _prio.set_priority()
import numpy as np, sympy, networkx as nx
from fractions import Fraction as Fr
t0 = time.time()
M = np.array([[int(c) for c in l.strip()] for l in open(r"C:/Users/yudai/source/repos/plane18-collineation-groups/code/order5/conjQ/Q_counterexample.txt") if l.strip()])
def Ym(M):
    Y = np.zeros((27, 39), dtype=np.int64)
    for E in range(27):
        for L in range(13): Y[E, 3*L+M[E, L]] = 1
    return Y
rng = np.random.default_rng(5)
rk = np.linalg.matrix_rank(Ym(M).astype(float))
while rk != 26:
    N = M.copy(); L = rng.integers(13); a, b = rng.choice(27, 2, replace=False); N[a, L], N[b, L] = N[b, L], N[a, L]
    r2 = np.linalg.matrix_rank(Ym(N).astype(float))
    if r2 >= rk: M, rk = N, r2
print('rank', rk, round(time.time()-t0, 1), flush=True)
Y = Ym(M); A = Y @ Y.T
true = [tuple(tuple(int(E) for E in np.where(M[:, L] == s)[0]) for s in range(3)) for L in range(13)]
kv = sympy.Matrix(A.tolist()).nullspace()[0]; den = sympy.ilcm(*[sympy.fraction(t)[1] for t in kv]); kv = np.array([int(t*den) for t in kv]); kv //= np.gcd.reduce(np.abs(kv))
Ainv = (sympy.Matrix(A.tolist()) + sympy.Matrix(kv.tolist()) * sympy.Matrix(kv.tolist()).T).inv()
Q = [[Fr(int(sympy.fraction(Ainv[a, b])[0]), int(sympy.fraction(Ainv[a, b])[1])) for b in range(27)] for a in range(27)]
ip = lambda s, t: sum(Q[a][b] for a in s for b in t)
def ok(e, dv, dw, sv, sw):
    if e*e != dv*dw: return False
    return e == 0 or (e > 0) == (sv*sw > 0)
# only test the true partitions (+ their sign vertices) for the clique property
V = []
for p in true:
    d = [Fr(9, 13) - ip(s, s) for s in p]; assert all(x >= 0 for x in d)
    for sg in itertools.product((1, -1), repeat=3):
        if any(d[i] == 0 and sg[i] == -1 for i in range(3)): continue
        if all(ok(Fr(-4, 13) - ip(p[i], p[j]), d[i], d[j], sg[i], sg[j]) for i, j in ((0, 1), (0, 2), (1, 2))): V.append((p, sg, d))
G = nx.Graph(); G.add_nodes_from(range(len(V)))
for a, b in itertools.combinations(range(len(V)), 2):
    (p, sp, dp), (q, sq, dq) = V[a], V[b]
    if p == q: continue
    if all(ok(Fr(1, 39) - ip(p[i], q[j]), dp[i], dq[j], sp[i], sq[j]) for i in range(3) for j in range(3)): G.add_edge(a, b)
mc = max(len(c) for c in nx.find_cliques(G))
print(dict(kerSupp=int((kv != 0).sum()), sum_d=str(sum(sum(v[2]) for v in V)/ (len(V)/13) if V else None), vertices=len(V), maxclique=mc), round(time.time()-t0, 1))
json.dump(dict(rank=int(rk), vertices=len(V), maxclique=mc), open('ctrl.json', 'w'))
