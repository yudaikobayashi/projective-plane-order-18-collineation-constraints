import sys, itertools, pickle
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from lslib import transversals
from ortools.sat.python import cp_model
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
T = transversals(L)
# all 3-plexes: 0/1 matrix with row/col/sym sums 3
def plexes(k):
    out = []
    rowsets = list(itertools.combinations(range(g), k))
    def rec(i, colc, symc, cur):
        if i == g:
            out.append(tuple(cur)); return
        for S in rowsets:
            ok = all(colc[j] < k for j in S) and all(symc[L[i][j]] < k for j in S)
            if not ok: continue
            # feasibility: remaining rows g-i-1 must fill remaining capacity -- automatic at end check
            for j in S: colc[j] += 1; symc[L[i][j]] += 1
            cur.append(S); rec(i+1, colc, symc, cur); cur.pop()
            for j in S: colc[j] -= 1; symc[L[i][j]] -= 1
    rec(0, [0]*g, [0]*g, [])
    return out
P3 = plexes(3)
print("transversals", len(T), "3-plexes", len(P3))
# covers: multisets of 18 transversals covering each cell 3 times -- enumerate all as multiplicity vectors
m = cp_model.CpModel(); x = [m.NewIntVar(0, 3, "") for _ in T]
for i in range(g):
    for j in range(g): m.Add(sum(x[a] for a, p in enumerate(T) if p[i] == j) == 3)
class CB(cp_model.CpSolverSolutionCallback):
    def __init__(s): super().__init__(); s.sols = []
    def on_solution_callback(s): s.sols.append(tuple(s.Value(v) for v in x))
cb = CB(); S = cp_model.CpSolver(); S.parameters.enumerate_all_solutions = True; S.parameters.num_workers = 1
S.Solve(m, cb)
print("3-fold covers (multiplicity vectors):", len(cb.sols))
from collections import Counter
print(Counter(tuple(sorted(c)) for c in cb.sols).most_common(10))
pickle.dump((T, P3, cb.sols), open("plex.pkl", "wb"))
