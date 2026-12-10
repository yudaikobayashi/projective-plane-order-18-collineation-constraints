"""Calibration of the closed-triple LP on real STD_3[3g;g] (g = 3: c9.txt, g = 4: N12).
For one closed block-class triple: build L, the Q-line transversals, the candidate blocks (general g),
check the real extra blocks are candidates, and that the pair-coverage LP is feasible."""
import sys, itertools, pickle
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory/o3Eglue")
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from jstat import load, blocks_of
g = int(sys.argv[1]); fn = sys.argv[2]; which = int(sys.argv[3]) if len(sys.argv) > 3 else 0
n, A = load(g, fn)[which]; lam = 3
B = blocks_of(n, g, A); cls = [B[i*g:(i+1)*g] for i in range(n)]
for a, b, c in itertools.combinations(range(n), 3):
    if all(any((X & Y) <= Z for Z in cls[c]) for X in cls[a] for Y in cls[b]): break
else: raise SystemExit("no closed triple")
Lsq = [[next(s for s, Z in enumerate(cls[c]) if (X & Y) <= Z) for Y in cls[b]] for X in cls[a]]
pts = sorted(set().union(*B)); pcls = sorted({p[0] for p in pts})
rowof = {p: next(r for r, X in enumerate(cls[a]) if p in X) for p in pts}
colof = {p: next(r for r, X in enumerate(cls[b]) if p in X) for p in pts}
# orbit (m, i): point class m, the point in row i
Q = []; orb = {}
for mi, k in enumerate(pcls):
    P = [p for p in pts if p[0] == k]; t = [None]*g
    for p in P: t[rowof[p]] = colof[p]; orb[p] = (mi, rowof[p])
    Q.append(tuple(t))
NQ = len(Q)
# candidate blocks for general g: lam-plexes (lam per row/col/sym) + matching to Q-lines
def plexes(k):
    out = []; rs = list(itertools.combinations(range(g), k))
    def rec(i, cc, sc, cur):
        if i == g: out.append(tuple(cur)); return
        for S in rs:
            if all(cc[j] < k and sc[Lsq[i][j]] < k for j in S):
                for j in S: cc[j] += 1; sc[Lsq[i][j]] += 1
                cur.append(S); rec(i+1, cc, sc, cur); cur.pop()
                for j in S: cc[j] -= 1; sc[Lsq[i][j]] -= 1
    rec(0, [0]*g, [0]*g, []); return out
cand = set()
for P in plexes(3):
    cells = [(i, j) for i in range(g) for j in P[i]]
    opts = [[m for m in range(NQ) if Q[m][ci] == cj] for (ci, cj) in cells]
    def rec(k, used, cur):
        if k == len(cells): cand.add(frozenset((m, cells[t][0]) for t, m in enumerate(cur))); return
        for m in opts[k]:
            if not used >> m & 1: cur.append(m); rec(k+1, used | 1 << m, cur); cur.pop()
    rec(0, 0, [])
real = [frozenset(orb[p] for p in X) for i in range(n) if i not in (a, b, c) for X in cls[i]]
print(f"g={g}: closed triple {(a,b,c)}, candidates {len(cand)}, real extra blocks {len(real)}, all real are candidates: {all(r in cand for r in real)}")
O = [(m, i) for m in range(NQ) for i in range(g)]; oid = {o: k for k, o in enumerate(O)}
cell = [(i, Q[m][i]) for (m, i) in O]
pairs = {}; nd = []
for x in range(len(O)):
    for y in range(x+1, len(O)):
        if O[x][0] == O[y][0] or cell[x] == cell[y]: continue
        (i, j), (i2, j2) = cell[x], cell[y]
        pairs[(x, y)] = len(nd); nd.append(lam - ((i == i2) + (j == j2) + (Lsq[i][j] == Lsq[i2][j2])))
cand = list(cand); rows, cols = [], []
for k, blk in enumerate(cand):
    ids = sorted(oid[o] for o in blk)
    for p in itertools.combinations(ids, 2): rows.append(pairs[p]); cols.append(k)
    for x in ids: rows.append(len(nd) + x); cols.append(k)
Am = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(nd) + len(O), len(cand)))
bb = np.array(nd + [n - 3]*len(O), float)
r = linprog(np.zeros(len(cand)), A_eq=Am, b_eq=bb, bounds=(0, None), method="highs")
print("pair-coverage LP status", r.status, r.message)
