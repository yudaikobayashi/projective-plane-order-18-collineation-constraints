"""J = 32 (the largest non-closed value): f = 3L except on an intercalate {r1,r2}x{c1,c2} (symbols a,b) where the
four cells carry {a^k b^(3-k)} / {a^(3-k) b^k} (k = 1, 2).  Find every (main-class rep L, intercalate, k) whose f is a
sum of 18 transversals (Q-lines), and enumerate those decompositions."""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
g = 6
def fmap(L, r1, r2, c1, c2, k):
    f = {}
    for r in range(g):
        for c in range(g): f[(r, c, L[r][c])] = 3
    a, b = L[r1][c1], L[r1][c2]
    for (r, c) in [(r1, c1), (r2, c2)]:
        f.pop((r, c, a), None); f[(r, c, a)] = k; f[(r, c, b)] = 3 - k
    for (r, c) in [(r1, c2), (r2, c1)]:
        f.pop((r, c, b), None); f[(r, c, b)] = k; f[(r, c, a)] = 3 - k
    return {e: v for e, v in f.items() if v}
def transversals(f):
    sup = {}
    for (r, c, s) in f: sup.setdefault(r, []).append((c, s))
    out = []
    def rec(r, cu, su, cur):
        if r == g: out.append(tuple(cur)); return
        for c, s in sup[r]:
            if not cu >> c & 1 and not su >> s & 1:
                cur.append((c, s)); rec(r + 1, cu | 1 << c, su | 1 << s, cur); cur.pop()
    rec(0, 0, 0, []); return out
def decomps(f, T, enum=True, limit=100000):
    m = cp_model.CpModel(); x = [m.NewIntVar(0, 3, "") for _ in T]
    for e, v in f.items():
        m.Add(sum(x[t] for t, tr in enumerate(T) if tr[e[0]] == (e[1], e[2])) == v)
    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(s): super().__init__(); s.sols = []
        def on_solution_callback(s):
            s.sols.append(tuple(s.Value(v) for v in x))
            if len(s.sols) >= limit: s.StopSearch()
    cb = CB(); S = cp_model.CpSolver(); S.parameters.num_workers = 1
    if enum: S.parameters.enumerate_all_solutions = True
    st = S.Solve(m, cb); return st, cb.sols
if __name__ == "__main__":
    reps = pickle.load(open("mainreps.pkl", "rb")); found = []
    for li, L in enumerate(reps):
        ints = [(r1, r2, c1, c2) for r1, r2 in itertools.combinations(range(g), 2) for c1, c2 in itertools.combinations(range(g), 2)
                if L[r1][c1] == L[r2][c2] and L[r1][c2] == L[r2][c1]]
        nfeas = 0
        for it in ints:
            for k in (1, 2):
                f = fmap(L, *it, k); T = transversals(f)
                st, sols = decomps(f, T)
                if sols:
                    nfeas += 1; found.append((li, it, k, T, sols))
        print(f"rep {li}: intercalates {len(ints)}, configs with an 18-transversal decomposition {nfeas}, "
              f"decompositions {[len(x[4]) for x in found if x[0]==li]}", flush=True)
    pickle.dump(found, open("j32_configs.pkl", "wb"))
