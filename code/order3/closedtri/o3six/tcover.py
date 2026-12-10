"""For every reduced Latin square of order g: is there a multiset of transversals
covering every cell exactly lam times?  (lam=3 is what an order-3 elation forces
on three block classes all of whose 36 block pairs are closed; see NOTES.)
usage: python tcover.py g lam"""
import sys, itertools
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
g = int(sys.argv[1]); lam = int(sys.argv[2])

def reduced(g):
    L = [[None]*g for _ in range(g)]
    for j in range(g): L[0][j] = j
    for i in range(g): L[i][0] = i
    cells = [(i, j) for i in range(1, g) for j in range(1, g)]
    def rec(k):
        if k == len(cells):
            yield [r[:] for r in L]; return
        i, j = cells[k]
        used = set(L[i][:j]) | {L[r][j] for r in range(i)}
        for s in range(g):
            if s not in used:
                L[i][j] = s
                yield from rec(k+1)
        L[i][j] = None
    yield from rec(0)

def transversals(L):
    out = []
    for p in itertools.permutations(range(g)):
        if len({L[i][p[i]] for i in range(g)}) == g: out.append(p)
    return out

def cover(L, T):
    if not T: return None
    m = cp_model.CpModel()
    x = [m.NewIntVar(0, lam, f"x{k}") for k in range(len(T))]
    for i in range(g):
        for j in range(g):
            m.Add(sum(x[k] for k, p in enumerate(T) if p[i] == j) == lam)
    s = cp_model.CpSolver(); s.parameters.num_workers = 1
    r = s.Solve(m)
    if r in (cp_model.OPTIMAL, cp_model.FEASIBLE): return [s.Value(v) for v in x]
    assert r == cp_model.INFEASIBLE, r
    return None

cnt = feas = 0; cache = {}
for L in reduced(g):
    cnt += 1
    T = transversals(L)
    key = tuple(map(tuple, L))
    sol = cover(L, T)
    if sol is not None:
        feas += 1
        if feas <= 3: print("FEASIBLE", L, len(T), [(T[k], v) for k, v in enumerate(sol) if v])
print(f"g={g} lam={lam}: reduced squares {cnt}, with a {lam}-fold transversal cover: {feas}")
