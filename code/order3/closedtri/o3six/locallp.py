"""Local LP at one orbit o: weights on candidate blocks through o, total 15, covering each other orbit o'
exactly need(o,o') times (need = 3 - base, 0 on the same Q-line / same cell)."""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
res = pickle.load(open("blocks.pkl", "rb"))
for ci, (Q, B) in enumerate(res):
    O = [(m, i) for m in range(18) for i in range(g)]; oid = {o: k for k, o in enumerate(O)}
    cell = [(i, Q[m][i]) for (m, i) in O]
    def need(a, b):
        if O[a][0] == O[b][0]: return 0
        ca, cb = cell[a], cell[b]
        if ca == cb: return 0
        return 3 - ((ca[0] == cb[0]) + (ca[1] == cb[1]) + (L[ca[0]][ca[1]] == L[cb[0]][cb[1]]))
    bids = [sorted(oid[o] for o in blk) for blk in B]
    infeas = []
    for a in range(108):
        cols = [k for k, ids in enumerate(bids) if a in ids]
        rows, cc = [], []
        for c, k in enumerate(cols):
            for b in bids[k]:
                rows.append(b); cc.append(c)
        A = sp.csr_matrix((np.ones(len(rows)), (rows, cc)), shape=(108, len(cols)))
        bb = np.array([15 if b == a else need(a, b) for b in range(108)], float)
        r = linprog(np.zeros(len(cols)), A_eq=A, b_eq=bb, bounds=(0, None), method="highs")
        if r.status == 2: infeas.append(a)
    print(f"cover {ci}: local LP infeasible at {len(infeas)} of 108 orbits; e.g. {[O[a] for a in infeas[:6]]}", flush=True)
