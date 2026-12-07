r"""Shared PG(2,3) labelling + gauge tree for o5sigma.
Points/lines of PG(2,3): vectors over {0,1,2}, normalized first nonzero = 1, in the order (1,a,b), (0,1,b), (0,0,1)
(the same order as gf3.points restricted to F3).  INC[L][P] = (L.P == 0 mod 3).
sigma[P][L] : tuple s with s[t] = Y  (tangent orbit t at P -> orbit Y on L), P not on L.
Gauge: sigma'_{P,L} = h_L o sigma_{P,L} o g_P^{-1}.  Tree (25 antiflags) = same as knuth.cpp."""
PTS = [(1, a, b) for a in range(3) for b in range(3)] + [(0, 1, b) for b in range(3)] + [(0, 0, 1)]
INC = [[sum(x * y for x, y in zip(L, P)) % 3 == 0 for P in PTS] for L in PTS]
ANTI = [(P, L) for P in range(13) for L in range(13) if not INC[L][P]]

def tree():
    T = set(); P0 = 0
    Ls = [L for L in range(13) if not INC[L][P0]]
    for L in Ls: T.add((P0, L))
    for P in range(1, 13):
        L = next(L for L in Ls if not INC[L][P]); T.add((P, L))
    for L in range(13):
        if INC[L][P0]:
            P = next(P for P in range(1, 13) if not INC[L][P]); T.add((P, L))
    assert len(T) == 25
    return sorted(T)

def comp(a, b):  # (a o b)(i) = a[b[i]]
    return tuple(a[i] for i in b)

def inv(a):
    r = [0] * len(a)
    for i, x in enumerate(a): r[x] = i
    return tuple(r)

def gauge_fix(sig, m):
    """Return (h, g) with h_L o sig[P][L] o g_P^{-1} = id on all tree edges (BFS over the tree)."""
    T = tree(); idm = tuple(range(m))
    h = {}; g = {0: idm}
    adjP = {}; adjL = {}
    for P, L in T: adjP.setdefault(P, []).append(L); adjL.setdefault(L, []).append(P)
    stack = [('P', 0)]
    while stack:
        kind, v = stack.pop()
        if kind == 'P':
            for L in adjP.get(v, []):
                if L not in h:  # h_L sig g_P^{-1} = id -> h_L = g_P sig^{-1}
                    h[L] = comp(g[v], inv(sig[v][L])); stack.append(('L', L))
        else:
            for P in adjL.get(v, []):
                if P not in g:  # g_P = h_L sig
                    g[P] = comp(h[v], sig[P][v]); stack.append(('P', P))
    assert len(h) == 13 and len(g) == 13
    return h, g

def apply_gauge(sig, h, g):
    return {P: {L: comp(comp(h[L], sig[P][L]), inv(g[P])) for L in sig[P]} for P in sig}
