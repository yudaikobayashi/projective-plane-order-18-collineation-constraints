"""LP relaxation: x_B >= 0 over candidate blocks; every orbit pair (different Q-lines) covered
exactly 3 - base times, every orbit in 15 blocks.  base = #{row, col, symbol} shared (3 if same cell)."""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
res = pickle.load(open("blocks.pkl", "rb"))
for ci, (Q, B) in enumerate(res):
    O = [(m, i) for m in range(18) for i in range(g)]; oid = {o: k for k, o in enumerate(O)}
    cell = lambda o: (o[1], Q[o[0]][o[1]])
    pairs = {}; rhs = []
    for a in range(108):
        for b in range(a+1, 108):
            oa, ob = O[a], O[b]
            if oa[0] == ob[0]: continue
            ca, cb = cell(oa), cell(ob)
            base = (ca[0] == cb[0]) + (ca[1] == cb[1]) + (L[ca[0]][ca[1]] == L[cb[0]][cb[1]])
            if ca == cb: base = 3
            pairs[(a, b)] = len(rhs); rhs.append(3 - base)
    npair = len(rhs)
    rows = []; cols = []
    for k, blk in enumerate(B):
        ids = sorted(oid[o] for o in blk)
        for a, b in itertools.combinations(ids, 2):
            r = pairs.get((a, b))
            if r is None: raise SystemExit("block has same-line pair?")
            rows.append(r); cols.append(k)
        for a in ids: rows.append(npair + a); cols.append(k)
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(npair + 108, len(B)))
    b = np.array(rhs + [15]*108, dtype=float)
    t0 = time.time()
    r = linprog(np.zeros(len(B)), A_eq=A, b_eq=b, bounds=(0, None), method="highs")
    print(f"cover {ci}: pairs {npair}, zero-pairs {rhs.count(0)}, LP status {r.status} ({r.message}) {time.time()-t0:.1f}s", flush=True)
