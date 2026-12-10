"""Projected LP on a subset S of Q-lines: weights on the projections B|S of candidate blocks,
each orbit of S in 15, each pair (different lines of S) covered need times.  usage: sublp.py cover s [maxsubsets]"""
import sys, pickle, itertools, time, random
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
ci, s = int(sys.argv[1]), int(sys.argv[2]); mx = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
Q, B = pickle.load(open("blocks.pkl", "rb"))[ci]
bl = [dict(blk) for blk in B]  # m -> i
def need(o, o2):
    (m, i), (m2, i2) = o, o2
    c, c2 = (i, Q[m][i]), (i2, Q[m2][i2])
    if c == c2: return 0
    return 3 - ((c[0] == c2[0]) + (c[1] == c2[1]) + (L[c[0]][c[1]] == L[c2[0]][c2[1]]))
subs = list(itertools.combinations(range(18), s)); random.seed(1); random.shuffle(subs)
bad = 0; done = 0
for S in subs[:mx]:
    proj = {tuple(b[m] for m in S) for b in bl}
    proj = list(proj)
    O = [(m, i) for m in S for i in range(g)]; oid = {o: k for k, o in enumerate(O)}
    prs = {}; nd = []
    for x in range(len(O)):
        for y in range(x+1, len(O)):
            if O[x][0] != O[y][0]: prs[(x, y)] = len(nd); nd.append(need(O[x], O[y]))
    rows, cols = [], []
    for k, pv in enumerate(proj):
        ids = sorted(oid[(m, pv[t])] for t, m in enumerate(S))
        for p in itertools.combinations(ids, 2): rows.append(prs[p]); cols.append(k)
        for x in ids: rows.append(len(nd) + x); cols.append(k)
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(nd) + len(O), len(proj)))
    r = linprog(np.zeros(len(proj)), A_eq=A, b_eq=np.array(nd + [15]*len(O), float), bounds=(0, None), method="highs")
    done += 1
    if r.status == 2:
        bad += 1
        if bad <= 5: print("INFEASIBLE subset", S, [tuple(Q[m]) for m in S], flush=True)
print(f"cover {ci} s={s}: {bad} infeasible of {done}")
