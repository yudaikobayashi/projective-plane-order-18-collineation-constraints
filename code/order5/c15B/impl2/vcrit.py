# impl2: own implementation of the A^{-1} 13-clique criterion (paper Prop. o5crit), side t (A = 18I+5J-B^TB)
# and side d (A = 18I+5J-BB^T). Written without reading crit.py / crit2.py / z9z3B code.
import sys, itertools, time
from fractions import Fraction
import numpy as np
import networkx as nx

def exact_inverse(A):
    n = len(A)
    M = [[Fraction(int(A[i][j])) for j in range(n)] + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None: return Fraction(0), None
        if p != c: M[c], M[p] = M[p], M[c]; det = -det
        pv = M[c][c]; det *= pv
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return det, [row[n:] for row in M]

def good_sets(Minv, target=9 / 13, tol=1e-6):
    n = 27
    res = []
    for a, b in itertools.combinations(range(n), 2):
        tail = np.arange(b + 1, n)
        if len(tail) < 7: continue
        q0 = Minv[a, a] + Minv[b, b] + 2 * Minv[a, b]
        v = Minv[a] + Minv[b]
        T = np.array(list(itertools.combinations(tail, 7)), dtype=np.int64)
        for s in range(0, len(T), 100000):
            t = T[s:s + 100000]
            q = q0 + 2 * v[t].sum(axis=1) + Minv[t[:, :, None], t[:, None, :]].sum(axis=(1, 2))
            for k in np.nonzero(np.abs(q - target) < tol)[0]:
                res.append((a, b) + tuple(int(x) for x in t[k]))
    return res

def qexact(Ainv, S, T):
    return sum(Ainv[i][j] for i in S for j in T)

def criterion(A, label=''):
    t0 = time.time()
    det, Ainv = exact_inverse(A.tolist())
    if det == 0:
        return {'det': 0}
    Af = np.array([[float(x) for x in r] for r in Ainv])
    cand = good_sets(Af)
    good = [S for S in cand if qexact(Ainv, S, S) == Fraction(9, 13)]
    gs = set(good)
    full = frozenset(range(27))
    parts = set()
    for S1, S2 in itertools.combinations(good, 2):
        if set(S1) & set(S2): continue
        S3 = tuple(sorted(full - set(S1) - set(S2)))
        if S3 in gs:
            parts.add(tuple(sorted([S1, S2, S3])))
    parts = sorted(parts)
    # sanity: within a partition the cross values must be -4/13
    for P in parts:
        for X, Y in itertools.combinations(P, 2):
            assert qexact(Ainv, X, Y) == Fraction(-4, 13)
    G = nx.Graph(); G.add_nodes_from(range(len(parts)))
    G2 = nx.Graph(); G2.add_nodes_from(range(len(parts)))
    nedge = 0; nedge_noF4 = 0
    if parts:
        X = np.zeros((len(parts), 3, 27))
        for u, P in enumerate(parts):
            for k, S in enumerate(P): X[u, k, list(S)] = 1
        W = np.einsum('ij,vbj->vbi', Af, X)
        pairs = []
        for u0 in range(0, len(parts), 100):
            Q = np.einsum('uai,vbi->uvab', X[u0:u0 + 100], W)   # float cross values
            okf = (np.abs(Q - 1 / 39) < 1e-6).all(axis=(2, 3))
            for du, v in zip(*np.nonzero(okf)):
                if v > u0 + du: pairs.append((u0 + du, v))
        for u, v in pairs:
            if all(qexact(Ainv, A_, B_) == Fraction(1, 39) for A_ in parts[u] for B_ in parts[v]):
                nedge_noF4 += 1; G2.add_edge(int(u), int(v))
                if (np.einsum('ai,bi->ab', X[u], X[v]) <= 5).all():
                    G.add_edge(int(u), int(v)); nedge += 1
    mc = max((len(c) for c in nx.find_cliques(G)), default=0)
    mc2 = max((len(c) for c in nx.find_cliques(G2)), default=0)
    return {'det': det, 'cand': len(cand), 'good': len(good), 'parts': len(parts), 'edges': nedge,
            'edges_noF4': nedge_noF4, 'maxclique': mc, 'maxclique_noF4': mc2, 'cond': float(np.linalg.cond(A.astype(float))),
            'time': time.time() - t0, 'parts_list': parts, 'G': G}
