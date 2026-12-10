"""Independent check of a certificate: maximise y(B) over ALL blocks directly with CP-SAT
(block = one row per Q-line, 3 per row/column/symbol of L, no two orbits in one cell), without the
candidate enumeration.  Also recomputes b.y from scratch.  usage: indep.py certfile"""
import sys, pickle, itertools
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
d = pickle.load(open(sys.argv[1], "rb")); Q, y, porb, oorb, npo = d["Q"], d["y"], d["porb"], d["oorb"], d["npo"]
# sanity: L Latin, Q a 3-fold transversal cover
assert all(sorted(r) == list(range(g)) for r in L) and all(sorted(L[i][j] for i in range(g)) == list(range(g)) for j in range(g))
for t in Q: assert sorted(t) == list(range(g)) and sorted(L[i][t[i]] for i in range(g)) == list(range(g))
for i in range(g):
    for j in range(g): assert sum(1 for t in Q if t[i] == j) == 3
w = lambda a, b: y[porb[(min(a, b), max(a, b))]]
M = cp_model.CpModel()
x = [[M.NewBoolVar("") for i in range(g)] for m in range(18)]   # Q-line m contributes its orbit in row i
for m in range(18): M.AddExactlyOne(x[m])
for i in range(g): M.Add(sum(x[m][i] for m in range(18)) == 3)
for j in range(g): M.Add(sum(x[m][i] for m in range(18) for i in range(g) if Q[m][i] == j) == 3)
for s in range(g): M.Add(sum(x[m][i] for m in range(18) for i in range(g) if L[i][Q[m][i]] == s) == 3)
for m in range(18):
    for m2 in range(m+1, 18):
        for i in range(g):
            if Q[m][i] == Q[m2][i]: M.AddBoolOr([x[m][i].Not(), x[m2][i].Not()])
terms = []
for m in range(18):
    for i in range(g):
        terms.append(y[npo + oorb[m*g+i]] * x[m][i])
for m in range(18):
    for m2 in range(m+1, 18):
        for i in range(g):
            for i2 in range(g):
                if Q[m][i] == Q[m2][i2] and i == i2: continue
                c = w(m*g+i, m2*g+i2)
                if c == 0: continue
                v = M.NewBoolVar("")
                if c > 0: M.AddImplication(v, x[m][i]); M.AddImplication(v, x[m2][i2])
                else: M.AddBoolOr([x[m][i].Not(), x[m2][i2].Not(), v])
                terms.append(c * v)
M.Maximize(sum(terms))
S = cp_model.CpSolver(); S.parameters.num_workers = 4; S.parameters.max_time_in_seconds = 900
st = S.Solve(M)
# b.y recomputed
O = [(m, i) for m in range(18) for i in range(g)]
cell = [(i, Q[m][i]) for (m, i) in O]
tot = 15*sum(y[npo + oorb[a]] for a in range(108))
for a in range(108):
    for b in range(a+1, 108):
        if O[a][0] == O[b][0] or cell[a] == cell[b]: continue
        (i, j), (i2, j2) = cell[a], cell[b]
        tot += (3 - ((i == i2) + (j == j2) + (L[i][j] == L[i2][j2]))) * w(a, b)
print(sys.argv[1], "CP-SAT", S.StatusName(st), "max y(B) =", S.ObjectiveValue(), " bound", S.BestObjectiveBound(), " b.y =", tot,
      "=> VERIFIED" if st == cp_model.OPTIMAL and S.ObjectiveValue() <= 0 and tot > 0 else "=> not verified")
