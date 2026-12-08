# z9z3BV: independent re-implementation of the projection/clique test.
# candidate 9-sets: meet-in-the-middle matrix products, exact filter = (uint64 congruence on adj(A)) & (float closeness),
# then exact Fraction check. Partitions, edges with exact integer arithmetic, max clique by own branch&bound
# (plus networkx cross-check).
import sys, itertools, json, time
from fractions import Fraction
import numpy as np

def exact_inv(A):
    n = len(A)
    M = [[Fraction(int(A[i][j])) for j in range(n)] + [Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return 0, None
        if p != c:
            M[c], M[p] = M[p], M[c]; det = -det
        det *= M[c][c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    inv = [row[n:] for row in M]
    return det, inv

def candidates(A):
    n = 27
    det, inv = exact_inv(A)
    assert det != 0
    D = int(det)
    adj = [[int(inv[i][j] * D) for j in range(n)] for i in range(n)]
    assert all(inv[i][j] * D == adj[i][j] for i in range(n) for j in range(n))
    adjU = np.array([[x % (1 << 64) for x in r] for r in adj], dtype=np.uint64)
    invF = np.array([[float(x) for x in r] for r in inv])
    target = np.uint64((9 * D) % (1 << 64))
    h1, h2 = list(range(13)), list(range(13, 27))
    out = []
    for k in range(0, 10):
        S1 = list(itertools.combinations(h1, k)); S2 = list(itertools.combinations(h2, 9 - k))
        if not S1 or not S2:
            continue
        X1 = np.zeros((len(S1), 13)); X2 = np.zeros((len(S2), 14))
        for i, s in enumerate(S1): X1[i, list(s)] = 1
        for i, s in enumerate(S2): X2[i, [x - 13 for x in s]] = 1
        # float
        q1 = np.einsum('ij,jk,ik->i', X1, invF[:13, :13], X1)
        q2 = np.einsum('ij,jk,ik->i', X2, invF[13:, 13:], X2)
        qf = q1[:, None] + q2[None, :] + 2 * (X1 @ invF[:13, 13:] @ X2.T)
        # uint64 (wrapping)
        U1 = X1.astype(np.uint64); U2 = X2.astype(np.uint64)
        u1 = ((U1 @ adjU[:13, :13]) * U1).sum(1, dtype=np.uint64)
        u2 = ((U2 @ adjU[13:, 13:]) * U2).sum(1, dtype=np.uint64)
        cross = (U1 @ adjU[:13, 13:]) @ U2.T
        qu = u1[:, None] + u2[None, :] + np.uint64(2) * cross
        ok = (np.uint64(13) * qu == target) & (np.abs(qf - 9 / 13) < 1e-6)
        for i, j in zip(*np.nonzero(ok)):
            s = S1[i] + S2[j]
            out.append(s)
    # exact check
    res = []
    for s in out:
        q = sum(adj[a][b] for a in s for b in s)
        if 13 * q == 9 * D:
            res.append(sum(1 << x for x in s))
    return D, adj, res, len(out)

def partitions(cands):
    cs = set(cands); full = (1 << 27) - 1
    L = sorted(cands); P = []
    for i, a in enumerate(L):
        if not (a & 1): continue  # first set contains element 0: canonical
        for b in L:
            if b & a: continue
            c = full ^ a ^ b
            if b < c and c in cs:
                P.append((a, b, c))
    return P

def edges(P, D, adj, use_f4=True):
    vecs = {}
    def vec(S):
        if S not in vecs:
            idx = [i for i in range(27) if S >> i & 1]
            vecs[S] = [sum(adj[i][j] for j in idx) for i in range(27)]
        return vecs[S]
    def form(S, T):
        v = vec(S); return sum(v[i] for i in range(27) if T >> i & 1)
    n = len(P); adjl = [0] * n; ne = 0
    for x in range(n):
        for y in range(x + 1, n):
            good = True
            for S in P[x]:
                for T in P[y]:
                    if 39 * form(S, T) != D or (use_f4 and bin(S & T).count('1') > 5):
                        good = False; break
                if not good: break
            if good:
                adjl[x] |= 1 << y; adjl[y] |= 1 << x; ne += 1
    return adjl, ne

def maxclique(adjl):
    n = len(adjl); best = [[]]
    def colour_bound(cand):
        # greedy colouring order for bound (Tomita MCQ style)
        order = []; col = []; c = 0; rest = cand
        while rest:
            c += 1; q = rest
            while q:
                v = (q & -q).bit_length() - 1
                q &= ~(1 << v); q &= ~adjl[v]
                rest &= ~(1 << v); order.append(v); col.append(c)
        return order, col
    def expand(R, cand):
        order, col = colour_bound(cand)
        for i in range(len(order) - 1, -1, -1):
            if len(R) + col[i] <= len(best[0]): return
            v = order[i]
            R2 = R + [v]; c2 = cand & adjl[v]
            if c2: expand(R2, c2)
            elif len(R2) > len(best[0]): best[0] = R2
            cand &= ~(1 << v)
    expand([], (1 << n) - 1 if n else 0)
    return best[0]

def run(name, A, f4=True):
    t = time.time()
    D, adj, cands, nraw = candidates(A)
    P = partitions(cands)
    adjl, ne = edges(P, D, adj, f4)
    mc = maxclique(adjl) if P else []
    adjl0, ne0 = edges(P, D, adj, False) if f4 else (adjl, ne)
    mc0 = maxclique(adjl0) if P else []
    import networkx as nx
    G = nx.Graph(); G.add_nodes_from(range(len(P)))
    for x in range(len(P)):
        for y in range(x + 1, len(P)):
            if adjl[x] >> y & 1: G.add_edge(x, y)
    nxmc = max((len(c) for c in nx.find_cliques(G)), default=0)
    r = dict(name=name, det=D, nraw=nraw, cands=len(cands), parts=len(P), edges=ne, maxclique=len(mc),
             nx_maxclique=nxmc, edges_noF4=ne0, maxclique_noF4=len(mc0), sec=round(time.time() - t, 1))
    print(json.dumps(r), flush=True)
    return r, cands, P, mc0
