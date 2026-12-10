"""Symmetry-reduced pair-coverage LP (dual / Farkas form) for cover ci, exact rational verification.
G = stabiliser of the cover in the autoparatopism group of L, extended by swaps of equal Q-lines.
Dual variables constant on G-orbits of orbit-pairs and of orbits (averaging a certificate keeps it valid)."""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from fractions import Fraction
from collections import Counter
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
ci = int(sys.argv[1]); Q, B = pickle.load(open("blocks.pkl", "rb"))[ci]
auts, _ = pickle.load(open("covorbs.pkl", "rb"))
def act_cell(a, i, j):
    perm, rp, cp, f = a
    t = (i, j, L[i][j]); t = (t[perm[0]], t[perm[1]], t[perm[2]])
    return rp[t[0]], cp[t[1]]
cellsT = [frozenset((i, Q[m][i]) for i in range(g)) for m in range(18)]
copies = {}
for m in range(18): copies.setdefault(cellsT[m], []).append(m)
O = [(m, i) for m in range(18) for i in range(g)]; oid = {o: k for k, o in enumerate(O)}
gens = []
for a in auts:
    img = [frozenset(act_cell(a, i, j) for (i, j) in cellsT[m]) for m in range(18)]
    if Counter(img) != Counter(cellsT): continue
    used = Counter(); mm = []
    for m in range(18):
        mm.append(copies[img[m]][used[img[m]]]); used[img[m]] += 1
    perm = [oid[(mm[m], act_cell(a, i, Q[m][i])[0])] for (m, i) in O]
    gens.append(perm)
for cs in copies.values():
    if len(cs) == 2:
        m1, m2 = cs
        perm = list(range(108))
        for i in range(g): perm[oid[(m1, i)]], perm[oid[(m2, i)]] = oid[(m2, i)], oid[(m1, i)]
        gens.append(perm)
print("stabiliser generators", len(gens))
# orbit of pairs / orbits under generated group (union-find closure)
def orbits_of(items, act):
    seen = {}; reps = []
    for it in items:
        if it in seen: continue
        idx = len(reps); reps.append(it); stack = [it]; seen[it] = idx
        while stack:
            x = stack.pop()
            for gp in gens:
                y = act(gp, x)
                if y not in seen: seen[y] = idx; stack.append(y)
    return seen, len(reps)
cell = [(i, Q[m][i]) for (m, i) in O]
def need(a, b):
    if O[a][0] == O[b][0] or cell[a] == cell[b]: return None
    (i, j), (i2, j2) = cell[a], cell[b]
    return 3 - ((i == i2) + (j == j2) + (L[i][j] == L[i2][j2]))
P = [(a, b) for a in range(108) for b in range(a+1, 108) if need(a, b) is not None]
porb, npo = orbits_of(P, lambda gp, p: tuple(sorted((gp[p[0]], gp[p[1]]))))
oorb, noo = orbits_of(list(range(108)), lambda gp, x: gp[x])
print("pair orbits", npo, "orbit orbits", noo, " group order <=", len(gens))
NV = npo + noo
obj = np.zeros(NV)
for p in P: obj[porb[p]] += need(*p)
for x in range(108): obj[npo + oorb[x]] += 15
rows = []
bids = [sorted(oid[o] for o in blk) for blk in B]
for ids in bids:
    r = np.zeros(NV)
    for p in itertools.combinations(ids, 2): r[porb[p]] += 1
    for x in ids: r[npo + oorb[x]] += 1
    rows.append(r)
A = np.unique(np.array(rows), axis=0)
print("distinct block rows", len(A), flush=True)
t0 = time.time()
r = linprog(-obj, A_ub=A, b_ub=np.zeros(len(A)), bounds=(-1, 1), method="highs")
print("dual LP status", r.status, "value", -r.fun, f"{time.time()-t0:.1f}s", flush=True)
if -r.fun > 1e-7:
    # re-solve with margin: A y <= 0, obj.y >= 1, minimise sum |y| is not needed; use limit_denominator
    for den in (10, 100, 1000, 10**4, 10**5, 10**6, 10**8):
        q = [Fraction(v).limit_denominator(den) for v in r.x]
        ok = all(sum(int(c)*q[k] for k, c in enumerate(row) if c) <= 0 for row in A)
        val = sum(Fraction(int(obj[k]))*q[k] for k in range(NV))
        if ok and val > 0:
            print("EXACT CERTIFICATE: den", den, "value", val, "nonzero dual vars", sum(1 for v in q if v)); 
            pickle.dump((porb, oorb, q, P), open(f"symcert_{ci}.pkl", "wb")); break
    else: print("rounding failed")
