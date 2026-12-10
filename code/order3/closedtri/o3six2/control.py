"""Positive control for genlp: real STD_3[9;3] (c9.txt) and N12 (s12.txt): every triple type with 0 < J < g^2
(and J = g^2): real blocks are candidates and the LP is feasible."""
import sys, itertools
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory/o3Eglue")
from jstat import load, blocks_of
from genlp import candidates, lp
def triple_data(n, g, A, a, b, c):
    B = blocks_of(n, g, A); cls = [B[i*g:(i+1)*g] for i in range(n)]
    pts = sorted(set().union(*B))
    where = lambda p, i: next(k for k, X in enumerate(cls[i]) if p in X)
    QL = []
    for k in range(n):
        row = [None]*g
        for p in pts:
            if p[0] == k: row[where(p, a)] = (where(p, b), where(p, c))
        QL.append(row)
    real = []
    for i in range(n):
        if i in (a, b, c): continue
        for X in cls[i]:
            real.append(tuple(where(p, a) for p in sorted(X)))  # sorted by point class = m
    J = sum(1 for X in cls[a] for Y in cls[b] if any((X & Y) <= Z for Z in cls[c]))
    return QL, real, J
for g, fn, idxs in [(3, r"C:/Users/yudai/Documents/plane11-work/code18/theory/o3Eglue/c9.txt", range(4)),
                    (4, r"C:/Users/yudai/Documents/plane11-work/code18/theory/o3Eglue/s12_probe.txt", [0])]:
    allS = load(g, fn)
    for wi in idxs:
        if wi >= len(allS): break
        n, A = allS[wi]; done = set()
        for a, b, c in itertools.combinations(range(n), 3):
            QL, real, J = triple_data(n, g, A, a, b, c)
            if J in done: continue
            done.add(J)
            cand = candidates(QL); cs = set(cand)
            _, _, r = lp(QL, cand)
            print(f"g={g} STD#{wi} triple {(a,b,c)} J={J}: candidates {len(cand)}, real blocks candidates: {all(x in cs for x in real)} ({len(real)}), LP status {r.status}", flush=True)
