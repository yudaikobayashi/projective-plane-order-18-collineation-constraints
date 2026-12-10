"""Generalised pair-covering LP for one triple of block classes (R1,R2,R3) of an STD_3[3g;g] (lam = 3).
Data: Q-lines m = 0..n-1, each a transversal: QL[m][r] = (c, s)  (row r = block of R1, c = block of R2, s = block of R3).
Orbit (m, r) has entry (r, c, s).  base(x,y) = [same r]+[same c]+[same s]  (identical entry -> 3).
Other blocks (n-3 classes): one orbit per m, 3 per row / col / symbol, no pair with base 3.
LP: x_B >= 0, every orbit in n-3 blocks, every pair (different m) in 3 - base blocks."""
import itertools
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
def entries(QL):
    return [[(r,) + tuple(QL[m][r]) for r in range(len(QL[m]))] for m in range(len(QL))]
def base(e1, e2):
    return 3 if e1 == e2 else (e1[0] == e2[0]) + (e1[1] == e2[1]) + (e1[2] == e2[2])
def candidates(QL):
    n = len(QL); g = len(QL[0]); E = entries(QL); out = []
    rc = [0]*g; cc = [0]*g; sc = [0]*g; cur = []; used = set()
    def rec(m):
        if m == n: out.append(tuple(cur)); return
        rem = n - m
        for r in range(g):
            e = E[m][r]
            if rc[r] == 3 or cc[e[1]] == 3 or sc[e[2]] == 3 or e in used: continue
            rc[r] += 1; cc[e[1]] += 1; sc[e[2]] += 1; used.add(e); cur.append(r)
            # look-ahead: remaining capacity must equal remaining picks (automatic) -- prune rows that can't be filled
            if all(3 - rc[x] <= rem - 1 for x in range(g)):
                rec(m + 1)
            rc[r] -= 1; cc[e[1]] -= 1; sc[e[2]] -= 1; used.discard(e); cur.pop()
    rec(0); return out
def build(QL):
    n = len(QL); g = len(QL[0]); E = entries(QL)
    O = [(m, r) for m in range(n) for r in range(g)]; oid = {o: k for k, o in enumerate(O)}
    pairs = {}; rhs = []
    for a in range(len(O)):
        for b in range(a + 1, len(O)):
            if O[a][0] == O[b][0]: continue
            pairs[(a, b)] = len(rhs); rhs.append(3 - base(E[O[a][0]][O[a][1]], E[O[b][0]][O[b][1]]))
    return O, oid, pairs, rhs
def lp(QL, cand):
    n = len(QL); O, oid, pairs, rhs = build(QL)
    rows, cols = [], []
    for k, B in enumerate(cand):
        ids = [oid[(m, r)] for m, r in enumerate(B)]
        for a, b in itertools.combinations(ids, 2): rows.append(pairs[(a, b)]); cols.append(k)
        for a in ids: rows.append(len(rhs) + a); cols.append(k)
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(rhs) + len(O), len(cand)))
    b = np.array(rhs + [n - 3]*len(O), float)
    return A, b, linprog(np.zeros(len(cand)), A_eq=A, b_eq=b, bounds=(0, None), method="highs")
