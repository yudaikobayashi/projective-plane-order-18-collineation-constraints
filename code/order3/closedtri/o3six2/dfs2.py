"""Second implementation of 'f is a sum of 18 transversals' (no CP-SAT): DFS that always covers the lexicographically
first remaining entry by a transversal through it (multiset, so transversals in non-decreasing order are not needed:
covering the first entry fixes the order).  f's regenerated with jlad's placement code (independent of j30.py's).
usage: dfs2.py h   (h = number of non-pure cells; h=4 is the J=32 control, must find decompositions)"""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
sys.argv = [sys.argv[0], sys.argv[1]]
import jlad
from jlad import patterns, nonpure_fillings
g = 6; h = int(sys.argv[1])
def decomposable(f):
    """exact cover with multiplicities: own transversal list, branch on the entry with fewest fitting transversals, memo of failed states"""
    ents = sorted(f); idx = {e: i for i, e in enumerate(ents)}
    byrow = [[e for e in ents if e[0] == r] for r in range(g)]
    Ts = []
    def gen(r, cu, su, cur):
        if r == g: Ts.append(tuple(cur)); return
        for e in byrow[r]:
            if not cu >> e[1] & 1 and not su >> e[2] & 1:
                cur.append(idx[e]); gen(r + 1, cu | 1 << e[1], su | 1 << e[2], cur); cur.pop()
    gen(0, 0, 0, [])
    through = [[t for t in Ts if i in t] for i in range(len(ents))]
    rem = [f[e] for e in ents]; failed = set()
    def rec():
        key = tuple(rem)
        if key in failed: return False
        best = None
        for i, v in enumerate(rem):
            if v:
                opts = [t for t in through[i] if all(rem[j] for j in t)]
                if not opts: failed.add(key); return False
                if best is None or len(opts) < len(best[1]): best = (i, opts)
        if best is None: return True
        for t in best[1]:
            for j in t: rem[j] -= 1
            ok = rec()
            for j in t: rem[j] += 1
            if ok: return True
        failed.add(key); return False
    return rec()
reps = pickle.load(open("mainreps.pkl", "rb")); pats = patterns(); seen = set(); nf = nd = 0; t0 = time.time()
for L in reps:
    places = set()
    for P in pats:
        prow = sorted({r for r, c in P}); pcol = sorted({c for r, c in P})
        for R in itertools.permutations(range(g), len(prow)):
            for Cc in itertools.permutations(range(g), len(pcol)):
                mr = dict(zip(prow, R)); mc = dict(zip(pcol, Cc)); places.add(frozenset((mr[r], mc[c]) for r, c in P))
    for Hs in places:
        H = sorted(Hs); rows = sorted({r for r, c in H}); cols = sorted({c for r, c in H})
        Rs = {r: sorted(L[r][c] for c in cols if (r, c) in Hs) for r in rows}; Cs = {c: sorted(L[r][c] for r in rows if (r, c) in Hs) for c in cols}
        for hh in nonpure_fillings(H, Rs, Cs):
            f = {(r, c, L[r][c]): 3 for r in range(g) for c in range(g) if (r, c) not in Hs}; f.update(hh)
            key = tuple(sorted(f.items()))
            if key in seen: continue
            seen.add(key); nf += 1; nd += decomposable(f)
print(f"h={h}: distinct f {nf}, decomposable (DFS) {nd} ({time.time()-t0:.0f}s)", flush=True)
