"""Second implementation for a certificate (QL, y) from j32cert.py / later ladders: block enumeration by CP-SAT (enumerate_all_solutions; constraints written from scratch),
own base / pair indexing, exact integer y(B) <= 0 for all blocks and b.y > 0.   usage: check2.py cert.pkl"""
import sys, pickle, itertools
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
d = pickle.load(open(sys.argv[1], "rb")); QL, y = d["QL"], d["y"]
n = len(QL); g = len(QL[0])
ent = {(m, r): (r, QL[m][r][0], QL[m][r][1]) for m in range(n) for r in range(g)}
# reproduce genlp's indexing of y independently: orbits ordered (m, r) lexicographically, pairs (a<b) of different m in lex order, then orbits
O = sorted(ent); pid = {}; k = 0
for a in range(len(O)):
    for b in range(a + 1, len(O)):
        if O[a][0] != O[b][0]: pid[O[a], O[b]] = k; k += 1
oy = {o: y[k + i] for i, o in enumerate(O)}
assert len(y) == k + len(O)
def bs(e, f): return 3 if e == f else sum(e[i] == f[i] for i in range(3))
by = sum((n - 3) * oy[o] for o in O) + sum((3 - bs(ent[p], ent[q])) * y[i] for (p, q), i in pid.items())
from ortools.sat.python import cp_model
M = cp_model.CpModel(); X = {(m, r): M.NewBoolVar("") for m in range(n) for r in range(g)}
for m in range(n): M.AddExactlyOne([X[m, r] for r in range(g)])
for r in range(g): M.Add(sum(X[m, r] for m in range(n)) == 3)
for c in range(g): M.Add(sum(X[o] for o in O if ent[o][1] == c) == 3)
for s_ in range(g): M.Add(sum(X[o] for o in O if ent[o][2] == s_) == 3)
for p, q in itertools.combinations(O, 2):
    if p[0] != q[0] and ent[p] == ent[q]: M.AddBoolOr([X[p].Not(), X[q].Not()])
class CB(cp_model.CpSolverSolutionCallback):
    def __init__(s): super().__init__(); s.best = None; s.cnt = 0
    def on_solution_callback(s):
        ch = [o for o in O if s.Value(X[o])]; s.cnt += 1
        v = sum(oy[o] for o in ch) + sum(y[pid[a, c]] for a, c in itertools.combinations(sorted(ch), 2))
        s.best = v if s.best is None else max(s.best, v)
cb = CB(); S = cp_model.CpSolver(); S.parameters.enumerate_all_solutions = True; S.parameters.num_workers = 1
st = S.Solve(M, cb); assert st == cp_model.OPTIMAL, S.StatusName(st)
best, cnt = cb.best, cb.cnt
print(f"{sys.argv[1]}: blocks {cnt}, max y(B) = {best}, b.y = {by} => {'VERIFIED' if best <= 0 and by > 0 else 'FAILED'}", flush=True)
