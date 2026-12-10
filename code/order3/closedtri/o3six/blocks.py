import sys, itertools, pickle
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
T, P3, covers = pickle.load(open("plex.pkl", "rb"))
auts, orbs = pickle.load(open("covorbs.pkl", "rb"))
def qlines(cv):
    Q = []
    for k, mlt in enumerate(cv): Q += [T[k]]*mlt
    return Q
def cand_blocks(Q):
    out = []
    for P in P3:
        cells = [(i, j) for i in range(g) for j in P[i]]
        # match each cell to a distinct Q-line through it; Q-line m through cell (i,j) iff Q[m][i]==j
        opts = [[m for m in range(18) if Q[m][c[0]] == c[1]] for c in cells]
        def rec(k, used, cur):
            if k == len(cells):
                out.append(frozenset((m, cells[t][0]) for t, m in enumerate(cur))); return
            for m in opts[k]:
                if not used >> m & 1:
                    cur.append(m); rec(k+1, used | 1 << m, cur); cur.pop()
        rec(0, 0, [])
    return out
res = []
for ci, cv in enumerate(orbs):
    Q = qlines(cv); B = cand_blocks(Q)
    print("cover", ci, "candidate blocks", len(B), flush=True)
    res.append((Q, B))
pickle.dump(res, open("blocks.pkl", "wb"))
