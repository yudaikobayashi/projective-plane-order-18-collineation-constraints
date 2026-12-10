"""Farkas certificate for the global pair-coverage LP (lp.py), verified in exact rationals.
Dual: max sum need_p y_p + 15 sum u_o  s.t. for every candidate block B: sum_{p in B} y_p + sum_{o in B} u_o <= 0,
-1 <= y, u <= 1.  Positive value => primal infeasible.   usage: farkas.py coverindex"""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from fractions import Fraction
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
ci = int(sys.argv[1]); Q, B = pickle.load(open("blocks.pkl", "rb"))[ci]
O = [(m, i) for m in range(18) for i in range(g)]; oid = {o: k for k, o in enumerate(O)}
cell = [(i, Q[m][i]) for (m, i) in O]
def need(a, b):
    if O[a][0] == O[b][0]: return None
    ca, cb = cell[a], cell[b]
    if ca == cb: return None
    return 3 - ((ca[0] == cb[0]) + (ca[1] == cb[1]) + (L[ca[0]][ca[1]] == L[cb[0]][cb[1]]))
pairs = {}; nd = []
for a in range(108):
    for b in range(a+1, 108):
        v = need(a, b)
        if v is not None: pairs[(a, b)] = len(nd); nd.append(v)
NP = len(nd); NV = NP + 108
bids = [sorted(oid[o] for o in blk) for blk in B]
rows, cols = [], []
for k, ids in enumerate(bids):
    for p in itertools.combinations(ids, 2): rows.append(k); cols.append(pairs[p])
    for a in ids: rows.append(k); cols.append(NP + a)
A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(bids), NV))
c = -np.array(nd + [15]*108, float)
t0 = time.time()
r = linprog(c, A_ub=A, b_ub=np.zeros(len(bids)), bounds=(-1, 1), method="highs-ds")
print("dual LP", r.status, "value", -r.fun, f"{time.time()-t0:.1f}s", flush=True)
y = r.x
best = None
for den in (1, 2, 3, 4, 6, 8, 12, 24, 48, 120, 360, 720, 5040):
    q = [Fraction(round(v*den), den) for v in y]
    ok = True
    for ids in bids:
        s = sum(q[pairs[p]] for p in itertools.combinations(ids, 2)) + sum(q[NP + a] for a in ids)
        if s > 0: ok = False; break
    val = sum(nd[p]*q[p] for p in range(NP)) + 15*sum(q[NP:])
    print("den", den, "all blocks <= 0:", ok, "value", val, flush=True)
    if ok and val > 0: best = (den, q, val); break
if best:
    den, q, val = best
    from collections import Counter
    print("CERTIFICATE VERIFIED (exact): value", val, " y-value distribution", Counter(q[:NP]).most_common(8), " u", Counter(q[NP:]).most_common(5))
    pickle.dump((pairs, q), open(f"cert_{ci}.pkl", "wb"))
