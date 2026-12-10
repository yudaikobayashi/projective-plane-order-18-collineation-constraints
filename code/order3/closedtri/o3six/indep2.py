"""Second independent check: enumerate all blocks Q-line by Q-line (choose the row of each m; row/col/symbol
counts <= 3; no two orbits in one cell), recompute everything from L and the cover, evaluate y(B) exactly.
usage: indep2.py certfile [certfile ...]"""
import sys, pickle
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
for fn in sys.argv[1:]:
    d = pickle.load(open(fn, "rb")); Q, y, porb, oorb, npo = d["Q"], d["y"], d["porb"], d["oorb"], d["npo"]
    for t in Q: assert sorted(t) == list(range(g)) and sorted(L[i][t[i]] for i in range(g)) == list(range(g))
    assert all(sum(1 for t in Q if t[i] == j) == 3 for i in range(g) for j in range(g))
    W = {}
    for (a, b), k in porb.items(): W[(a, b)] = W[(b, a)] = y[k]
    U = [y[npo + oorb[a]] for a in range(108)]
    cnt = [0]; best = [-10**9]
    rc = [0]*g; cc = [0]*g; sc = [0]*g; used = set(); chosen = []
    def rec(m, val):
        if m == 18:
            cnt[0] += 1; best[0] = max(best[0], val); return
        for i in range(g):
            j = Q[m][i]; s = L[i][j]
            if rc[i] == 3 or cc[j] == 3 or sc[s] == 3 or (i, j) in used: continue
            a = m*g + i
            dv = U[a] + sum(W[(a, b)] for b in chosen)
            rc[i] += 1; cc[j] += 1; sc[s] += 1; used.add((i, j)); chosen.append(a)
            rec(m+1, val + dv)
            rc[i] -= 1; cc[j] -= 1; sc[s] -= 1; used.discard((i, j)); chosen.pop()
    rec(0, 0)
    O = [(m, i) for m in range(18) for i in range(g)]; cell = [(i, Q[m][i]) for (m, i) in O]
    tot = 15*sum(U)
    for a in range(108):
        for b in range(a+1, 108):
            if O[a][0] == O[b][0] or cell[a] == cell[b]: continue
            (i, j), (i2, j2) = cell[a], cell[b]
            tot += (3 - ((i == i2) + (j == j2) + (L[i][j] == L[i2][j2]))) * W[(a, b)]
    print(fn, "blocks", cnt[0], "max y(B)", best[0], "b.y", tot, "VERIFIED" if best[0] <= 0 < tot else "FAIL", flush=True)
