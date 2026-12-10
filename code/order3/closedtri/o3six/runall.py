"""All 64 three-fold transversal covers of the (unique) order-6 square, no symmetry reduction of covers.
Per cover: candidate blocks, integer Farkas certificate on orbits of the cover's stabiliser (generators
from the autoparatopism group; soundness does not depend on them), exact check against every block.
Done-records: runs/cover_XX.done (restartable)."""
import sys, os, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
os.chdir(os.path.dirname(os.path.abspath(__file__))); os.makedirs("runs", exist_ok=True)
import numpy as np
from collections import Counter
from scipy.optimize import milp, LinearConstraint, Bounds
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
T, P3, covers = pickle.load(open("plex.pkl", "rb"))
auts, _ = pickle.load(open("covorbs.pkl", "rb"))
def act_cell(a, i, j):
    perm, rp, cp, f = a
    t = (i, j, L[i][j]); t = (t[perm[0]], t[perm[1]], t[perm[2]])
    return rp[t[0]], cp[t[1]]
for ci, cv in enumerate(covers):
    done = f"runs/cover_{ci:02d}.done"
    if os.path.exists(done): continue
    t0 = time.time()
    Q = []
    for k, mlt in enumerate(cv): Q += [T[k]]*mlt
    O = [(m, i) for m in range(18) for i in range(g)]; oid = {o: k for k, o in enumerate(O)}
    cell = [(i, Q[m][i]) for (m, i) in O]
    B = []
    for Pp in P3:
        cells = [(i, j) for i in range(g) for j in Pp[i]]
        opts = [[m for m in range(18) if Q[m][c[0]] == c[1]] for c in cells]
        def rec(k, used, cur):
            if k == len(cells): B.append(sorted(oid[(m, cells[t][0])] for t, m in enumerate(cur))); return
            for m in opts[k]:
                if not used >> m & 1: cur.append(m); rec(k+1, used | 1 << m, cur); cur.pop()
        rec(0, 0, [])
    def need(a, b):
        if O[a][0] == O[b][0] or cell[a] == cell[b]: return None
        (i, j), (i2, j2) = cell[a], cell[b]
        return 3 - ((i == i2) + (j == j2) + (L[i][j] == L[i2][j2]))
    P = [(a, b) for a in range(108) for b in range(a+1, 108) if need(a, b) is not None]
    cellsT = [frozenset((i, Q[m][i]) for i in range(g)) for m in range(18)]
    copies = {}
    for m in range(18): copies.setdefault(cellsT[m], []).append(m)
    gens = []
    for a in auts:
        img = [frozenset(act_cell(a, i, j) for (i, j) in cellsT[m]) for m in range(18)]
        if Counter(img) != Counter(cellsT): continue
        used = Counter(); mm = []
        for m in range(18): mm.append(copies[img[m]][used[img[m]]]); used[img[m]] += 1
        gens.append([oid[(mm[m], act_cell(a, i, Q[m][i])[0])] for (m, i) in O])
    for cs in copies.values():
        if len(cs) == 2:
            perm = list(range(108))
            for i in range(g): perm[oid[(cs[0], i)]], perm[oid[(cs[1], i)]] = oid[(cs[1], i)], oid[(cs[0], i)]
            gens.append(perm)
    def orbits_of(items, act):
        seen = {}; n = 0
        for it in items:
            if it in seen: continue
            seen[it] = n; stack = [it]
            while stack:
                x = stack.pop()
                for gp in gens:
                    y = act(gp, x)
                    if y not in seen: seen[y] = n; stack.append(y)
            n += 1
        return seen, n
    porb, npo = orbits_of(P, lambda gp, p: tuple(sorted((gp[p[0]], gp[p[1]]))))
    oorb, noo = orbits_of(list(range(108)), lambda gp, x: gp[x])
    NV = npo + noo
    obj = np.zeros(NV)
    for p in P: obj[porb[p]] += need(*p)
    for x in range(108): obj[npo + oorb[x]] += 15
    rows = set()
    for ids in B:
        r = [0]*NV
        for p in itertools.combinations(ids, 2): r[porb[p]] += 1
        for x in ids: r[npo + oorb[x]] += 1
        rows.add(tuple(r))
    A = np.array(sorted(rows), float)
    res = milp(c=np.zeros(NV), constraints=[LinearConstraint(A, -np.inf, 0), LinearConstraint(obj.reshape(1, -1), 1, np.inf)],
               integrality=np.ones(NV), bounds=Bounds(-50, 50), options={"time_limit": 900})
    if res.x is None:
        line = f"cover {ci}: NO CERTIFICATE ({res.message})"
    else:
        y = [int(round(v)) for v in res.x]
        worst = max(sum(y[porb[p]] for p in itertools.combinations(ids, 2)) + sum(y[npo + oorb[x]] for x in ids) for ids in B)
        val = sum(need(*p)*y[porb[p]] for p in P) + 15*sum(y[npo + oorb[x]] for x in range(108))
        ok = worst <= 0 and val > 0
        line = f"cover {ci}: blocks {len(B)} vars {NV} maxblock {worst} b.y {val} {'CERT_OK' if ok else 'CERT_BAD'} {time.time()-t0:.0f}s"
        pickle.dump(dict(Q=Q, y=y, porb=porb, oorb=oorb, npo=npo), open(f"runs/cert_{ci:02d}.pkl", "wb"))
    print(line, flush=True); open(done, "w").write(line + "\n")
print("ALLDONE", flush=True); open("runs/ALLDONE", "w").write("ok\n")
