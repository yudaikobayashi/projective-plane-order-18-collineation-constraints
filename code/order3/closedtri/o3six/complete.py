"""Closed-triple subcase of the order-3 elation (type E) of a plane of order 18.
Given an order-6 Latin square L (rows=R1-blocks, cols=R2-blocks, symbols=R3-blocks),
search for: a 3-fold transversal cover t_0..t_17 (Q-lines) and k further block classes,
each a partition of the 108 orbits (m,i) [Q-line m, row i] into 6 blocks with
 - one orbit per Q-line, 3 orbits per row / column / symbol of L,
 - blocks of different classes meet in exactly 3 orbits,
 - co-occurrence of two orbits on different Q-lines <= 3 (exact 3 if k = 15).
usage: python complete.py repindex k timelimit [cover-index or -1 = free cover]"""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
from lslib import transversals
reps = pickle.load(open("reps.pkl", "rb"))
ri, k, tl = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
L = reps[ri]; g = 6; T = transversals(L); NQ = 18
M = cp_model.CpModel()
# cover: y[m][a] = Q-line m uses transversal a; lex ordering of chosen index
y = [[M.NewBoolVar("") for _ in T] for m in range(NQ)]
idx = []
for m in range(NQ):
    M.AddExactlyOne(y[m]); v = M.NewIntVar(0, len(T)-1, ""); M.Add(v == sum(a*y[m][a] for a in range(len(T)))); idx.append(v)
for m in range(NQ-1): M.Add(idx[m] <= idx[m+1])
for i in range(g):
    for j in range(g): M.Add(sum(y[m][a] for m in range(NQ) for a, p in enumerate(T) if p[i] == j) == 3)
# col[m][i][j] = orbit (m,i) is in column j
col = [[[M.NewBoolVar("") for j in range(g)] for i in range(g)] for m in range(NQ)]
for m in range(NQ):
    for i in range(g):
        for j in range(g): M.Add(col[m][i][j] == sum(y[m][a] for a, p in enumerate(T) if p[i] == j))
O = [(m, i) for m in range(NQ) for i in range(g)]
def sym_ind(m, i, s):  # orbit in symbol s: column j with L[i][j]==s
    j = L[i].index(s); return col[m][i][j]
z = [[[M.NewBoolVar("") for b in range(g)] for o in O] for r in range(k)]
for r in range(k):
    for oi in range(len(O)): M.AddExactlyOne(z[r][oi])
    for m in range(NQ):
        for b in range(g): M.AddExactlyOne([z[r][m*g+i][b] for i in range(g)])
    for b in range(g):
        for i in range(g): M.Add(sum(z[r][m*g+i][b] for m in range(NQ)) == 3)
        for j in range(g):
            terms = []
            for m in range(NQ):
                for i in range(g):
                    w = M.NewBoolVar(""); M.AddBoolAnd([z[r][m*g+i][b], col[m][i][j]]).OnlyEnforceIf(w)
                    M.AddBoolOr([z[r][m*g+i][b].Not(), col[m][i][j].Not()]).OnlyEnforceIf(w.Not()); terms.append(w)
            M.Add(sum(terms) == 3)
        for s in range(g):
            terms = []
            for m in range(NQ):
                for i in range(g):
                    c = sym_ind(m, i, s); w = M.NewBoolVar(""); M.AddBoolAnd([z[r][m*g+i][b], c]).OnlyEnforceIf(w)
                    M.AddBoolOr([z[r][m*g+i][b].Not(), c.Not()]).OnlyEnforceIf(w.Not()); terms.append(w)
            M.Add(sum(terms) == 3)
# normalise block labels of each class on Q-line 0
for r in range(k):
    for i in range(g): M.Add(z[r][i][i] == 1)
# blocks of different extra classes meet in 3
for r in range(k):
    for r2 in range(r+1, k):
        for b in range(g):
            for b2 in range(g):
                terms = []
                for oi in range(len(O)):
                    w = M.NewBoolVar(""); M.AddBoolAnd([z[r][oi][b], z[r2][oi][b2]]).OnlyEnforceIf(w)
                    M.AddBoolOr([z[r][oi][b].Not(), z[r2][oi][b2].Not()]).OnlyEnforceIf(w.Not()); terms.append(w)
                M.Add(sum(terms) == 3)
# co-occurrence: same cell (same row & same column) -> never together in an extra class
for r in range(k):
    for m in range(NQ):
        for m2 in range(m+1, NQ):
            for i in range(g):
                for j in range(g):
                    for b in range(g):
                        # col[m][i][j] & col[m2][i][j] -> not both in block b
                        M.AddBoolOr([col[m][i][j].Not(), col[m2][i][j].Not(), z[r][m*g+i][b].Not(), z[r][m2*g+i][b].Not()])
S = cp_model.CpSolver(); S.parameters.max_time_in_seconds = tl; S.parameters.num_workers = 4
t0 = time.time(); res = S.Solve(M)
print(f"rep {ri} k={k}: {S.StatusName(res)} {time.time()-t0:.1f}s  |T|={len(T)}", flush=True)
if res in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    tt = [T[S.Value(idx[m])] for m in range(NQ)]
    print("cover", tt)
    blocks = [[[o for oi, o in enumerate(O) if S.Value(z[r][oi][b])] for b in range(g)] for r in range(k)]
    pickle.dump((L, tt, blocks), open(f"sol_{ri}_{k}.pkl", "wb"))
