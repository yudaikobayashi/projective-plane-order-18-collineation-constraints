"""Main-class (paratopy) representatives of Latin squares of order 6, via the exact canon of o3six/classes2.py."""
import sys, pickle, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory/o3six")
from lslib import reduced
import itertools
g = 6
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
        cp = sorted(range(g), key=lambda j: R[0][j])
        R2 = [[row[j] for j in cp] for row in R]
        pi = [None]*g
        for i in range(g): pi[R2[i][0]] = i
        inv = [None]*g
        for a in range(g): inv[pi[a]] = a
        R3 = tuple(tuple(pi[R2[i][inv[j]]] for j in range(g)) for i in range(g))
        if best is None or R3 < best: best = R3
    return best
def canon(L): return min(canon_isotopy(M) for M in conjugates(L))
t0 = time.time(); reps = {}
for k, L in enumerate(reduced(g)):
    c = canon(L)
    if c not in reps: reps[c] = [list(r) for r in c]
print(len(reps), "main classes", f"{time.time()-t0:.0f}s")
pickle.dump(list(reps.values()), open("mainreps.pkl", "wb"))
