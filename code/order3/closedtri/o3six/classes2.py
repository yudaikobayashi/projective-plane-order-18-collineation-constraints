"""Order-6 Latin squares with a 3-fold transversal cover, grouped by an exact canonical form
under isotopy + conjugacy (paratopy).  Canonical form: min over 6 conjugates, all row perms
(720) with columns/symbols then normalised (first row identity, first column sorted)."""
import sys, itertools, pickle
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
from lslib import reduced, transversals
g = 6
def hascover(L, T, lam=3):
    m = cp_model.CpModel(); x = [m.NewIntVar(0, lam, "") for _ in T]
    for i in range(g):
        for j in range(g): m.Add(sum(x[k] for k, p in enumerate(T) if p[i] == j) == lam)
    s = cp_model.CpSolver(); s.parameters.num_workers = 1
    return s.Solve(m) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
def conjugates(L):
    trip = [(i, j, L[i][j]) for i in range(g) for j in range(g)]
    for perm in itertools.permutations(range(3)):
        M = [[None]*g for _ in range(g)]
        for t in trip: M[t[perm[0]]][t[perm[1]]] = t[perm[2]]
        yield M
def canon_isotopy(L):
    best = None
    for rp in itertools.permutations(range(g)):
        R = [L[r] for r in rp]
        # symbols: relabel so first row is identity after column perm; columns: sort so first row = 0..5
        # first row R[0]: choose column order so that R[0] becomes identity under symbol map s->s; then
        # equivalently: columns ordered by R[0] value, symbols relabelled by first column? do: col perm puts R[0] sorted;
        cp = sorted(range(g), key=lambda j: R[0][j])
        R2 = [[row[j] for j in cp] for row in R]       # first row = 0..5
        # remaining freedom: simultaneous symbol relabel + column perm keeping first row identity = one perm pi applied to both
        # canonical: choose pi so that first column becomes increasing?  first column = R2[i][0]; apply pi to symbols and columns
        # pi determined by requiring second row ... simply minimise over all 720 pi is too slow; use: pi maps R2[i][0] -> i
        pi = [None]*g
        for i in range(g): pi[R2[i][0]] = i
        inv = [None]*g
        for a in range(g): inv[pi[a]] = a
        R3 = tuple(tuple(pi[R2[i][inv[j]]] for j in range(g)) for i in range(g))
        if best is None or R3 < best: best = R3
    return best
def canon(L): return min(canon_isotopy(M) for M in conjugates(L))
reps = {}
for L in reduced(g):
    T = transversals(L)
    if not hascover(L, T): continue
    c = canon(L)
    reps.setdefault(c, [L, 0])[1] += 1
print("paratopy classes with a 3-fold transversal cover:", len(reps))
for c, (L, n) in reps.items(): print(n, len(transversals(L)), L)
pickle.dump([v[0] for v in reps.values()], open("reps.pkl", "wb"))
