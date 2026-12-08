# c15verify: independent implementation of the A^{-1} 13-clique test (paper Prop. o5crit)
# and of the corank-1 signed version (LOG § o5det0). Exact integer/rational arithmetic throughout;
# the only float use is the prefilter of the singular case (inequality), with a wide margin.
# Written from the statements only (no code imported from z9z3B / c15Q / c15heavy / o5det0).
import os, ctypes, numpy as np
from fractions import Fraction as Fr

N = 27
FULL = (1 << N) - 1
P1, P2 = 2147483629, 2147483587
_dll = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'enum9.dll'))
_dll.enum_mod.restype = ctypes.c_int64
_dll.enum_mod.argtypes = [ctypes.c_void_p, ctypes.c_int64, ctypes.c_int64, ctypes.c_void_p, ctypes.c_int64, ctypes.c_int64, ctypes.c_void_p, ctypes.c_int64]
_dll.enum_ker.restype = ctypes.c_int64
_dll.enum_ker.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_double, ctypes.c_void_p, ctypes.c_int64]


def _isprime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
assert _isprime(P1) and _isprime(P2)


def adj_det(A):
    """integer adjugate and determinant by fraction-free Gauss-Jordan on [A | I]; verified A*adj = det*I."""
    n = len(A)
    M = [[int(A[i][j]) for j in range(n)] + [int(i == j) for j in range(n)] for i in range(n)]
    prev, sign = 1, 1
    for k in range(n):
        p = next((i for i in range(k, n) if M[i][k] != 0), None)
        if p is None: return None, 0
        if p != k: M[k], M[p] = M[p], M[k]; sign = -sign
        pk = M[k][k]; rk = M[k]
        for i in range(n):
            if i == k: continue
            ri = M[i]; f = ri[k]
            M[i] = [(pk * ri[j] - f * rk[j]) // prev for j in range(2 * n)]
        prev = pk
    det = prev * sign  # after full elimination every diagonal entry equals the last pivot (= +-det)
    # left block is prev*I; so right block = prev * A^{-1} = (det*sign) A^{-1}
    adj = [[M[i][n + j] * sign for j in range(n)] for i in range(n)]
    for i in range(n):  # exact self-check A*adj = det*I
        for j in range(n):
            s = sum(int(A[i][l]) * adj[l][j] for l in range(n))
            assert s == (det if i == j else 0), 'adj check failed'
    return adj, det


def bits(m): return [i for i in range(N) if m >> i & 1]


def max_clique(n, adj):
    """own branch and bound (greedy colouring bound), adj = list of int bitsets."""
    best = [0, []]
    def colour_order(P):
        order, bounds, col = [], [], 0
        U = P
        while U:
            col += 1; Q = U
            while Q:
                v = (Q & -Q).bit_length() - 1
                Q &= ~adj[v]; Q &= ~(1 << v); U &= ~(1 << v)
                order.append(v); bounds.append(col)
        return order, bounds
    def expand(R, P):
        order, bounds = colour_order(P)
        for idx in range(len(order) - 1, -1, -1):
            if len(R) + bounds[idx] <= best[0]: return
            v = order[idx]
            R2 = R + [v]; P2 = P & adj[v]
            if P2: expand(R2, P2)
            elif len(R2) > best[0]: best[0] = len(R2); best[1] = R2
            P &= ~(1 << v)
    if n: expand([], (1 << n) - 1)
    return best[0], best[1]


def partitions_of(masks):
    S = set(masks); out = []
    ms = sorted(masks)
    for i, a in enumerate(ms):
        for b in ms[i + 1:]:
            if a & b: continue
            c = FULL ^ a ^ b
            if c > b and c in S: out.append((a, b, c))
    return out


def crit_regular(A, f4=True):
    """Prop. o5crit for nonsingular A (27x27 integer). returns dict; maxclique must be 13 for a plane."""
    adj, det = adj_det(A)
    assert det != 0
    a1 = np.array([[x % P1 for x in r] for r in adj], dtype=np.int64)
    a2 = np.array([[x % P2 for x in r] for r in adj], dtype=np.int64)
    inv13_1, inv13_2 = pow(13, -1, P1), pow(13, -1, P2)
    t1, t2 = 9 * det % P1 * inv13_1 % P1, 9 * det % P2 * inv13_2 % P2
    cap = 1 << 22; out = np.zeros(cap, dtype=np.int64)
    cnt = _dll.enum_mod(a1.ctypes.data, P1, t1, a2.ctypes.data, P2, t2, out.ctypes.data, cap)
    assert cnt <= cap
    cand = [int(m) for m in out[:cnt]]
    # exact: 13 * 1_S^T adj 1_S == 9 det
    vec = {}
    masks = []
    for m in cand:
        b = bits(m)
        v = [sum(adj[i][j] for i in b) for j in range(N)]   # row vector 1_S^T adj
        if 13 * sum(v[j] for j in b) == 9 * det:
            masks.append(m); vec[m] = v
    def ip(x, y): return sum(vec[x][j] for j in bits(y))
    parts = partitions_of(masks)
    for (a, b, c) in parts:  # proved automatic (-4/13); checked as a consistency test
        assert 13 * ip(a, b) == -4 * det and 13 * ip(a, c) == -4 * det and 13 * ip(b, c) == -4 * det
    good = {}
    def ok(x, y):
        key = (x, y) if x < y else (y, x)
        if key not in good:
            good[key] = (39 * ip(x, y) == det) and (not f4 or bin(x & y).count('1') <= 5)
        return good[key]
    n = len(parts); nb = [0] * n; edges = 0
    for i in range(n):
        for j in range(i + 1, n):
            if all(ok(x, y) for x in parts[i] for y in parts[j]):
                nb[i] |= 1 << j; nb[j] |= 1 << i; edges += 1
    mc, cl = max_clique(n, nb)
    return dict(det_nonzero=True, cand_mod=cnt, sets=len(masks), partitions=n, edges=edges, maxclique=mc,
                clique=[parts[i] for i in cl])


# ---------- singular case ----------
def rational_kernel(A):
    n = len(A); M = [[Fr(int(x)) for x in r] for r in A]
    piv = []; r = 0
    for c in range(n):
        p = next((i for i in range(r, n) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]; M[r] = [x * inv for x in M[r]]
        for i in range(n):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [M[i][j] - f * M[r][j] for j in range(n)]
        piv.append(c); r += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        v = [Fr(0)] * n; v[fc] = Fr(1)
        for i, pc in enumerate(piv): v[pc] = -M[i][fc]
        basis.append(v)
    return basis


def _prim(v):
    from math import gcd, lcm
    L = 1
    for x in v: L = lcm(L, x.denominator)
    w = [int(x * L) for x in v]; g = 0
    for x in w: g = gcd(g, x)
    return [x // g for x in w]


def crit_singular(A, f4=True, tol=1e-5):
    """corank-1 signed clique test (necessary condition). returns dict with corank and maxclique."""
    ker = rational_kernel(A)
    m = len(ker)
    if m == 0: return dict(corank=0)
    if m > 1: return dict(corank=m, note='corank>=2 not implemented')
    k = _prim(ker[0])
    Ai = [[int(A[i][j]) for j in range(N)] for i in range(N)]
    assert all(sum(Ai[i][j] * k[j] for j in range(N)) == 0 for i in range(N))
    Mk = [[Ai[i][j] + k[i] * k[j] for j in range(N)] for i in range(N)]  # = A on k-perp, nonsingular
    adj, det = adj_det(Mk)
    assert det > 0
    Mf = np.linalg.inv(np.array(Mk, dtype=float))
    cap = 1 << 22; out = np.zeros(cap, dtype=np.int64)
    karr = np.array(k, dtype=np.int64)
    cnt = _dll.enum_ker(karr.ctypes.data, np.ascontiguousarray(Mf).ctypes.data, 9 / 13 + tol, out.ctypes.data, cap)
    assert cnt <= cap
    vec = {}; masks = []; dS = {}
    for mm in out[:cnt]:
        mm = int(mm); b = bits(mm)
        assert sum(k[i] for i in b) == 0
        v = [sum(adj[i][j] for i in b) for j in range(N)]
        val = Fr(sum(v[j] for j in b), det)
        if val <= Fr(9, 13):
            masks.append(mm); vec[mm] = v; dS[mm] = Fr(9, 13) - val
    # float-gap diagnostic: smallest float slack among rejected/accepted near threshold is tiny relative to tol
    def x(a, b): return Fr(sum(vec[a][j] for j in bits(b)), det)
    def sqrt_rat(q):
        if q == 0: return Fr(0)
        from math import isqrt
        a, b = q.numerator, q.denominator
        ra, rb = isqrt(a), isqrt(b)
        return Fr(ra, rb) if ra * ra == a and rb * rb == b else None
    def prod_ok(e, da, db, sa, sb):
        # need u_a u_b = e with u_a = sa*sqrt(da), u_b = sb*sqrt(db)
        if e * e != da * db: return False
        if e == 0: return True
        return (e > 0) == (sa * sb > 0)
    parts = partitions_of(masks)
    verts = []  # (partition, signs)
    for p in parts:
        seen = set()
        for sg in [(a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)]:
            sg2 = tuple(s if dS[p[i]] != 0 else 1 for i, s in enumerate(sg))
            if sg2 in seen: continue
            seen.add(sg2)
            good = True
            for i in range(3):
                for j in range(i + 1, 3):
                    e = Fr(-4, 13) - x(p[i], p[j])
                    if not prod_ok(e, dS[p[i]], dS[p[j]], sg2[i], sg2[j]): good = False
            if good: verts.append((p, sg2))
    n = len(verts); nb = [0] * n; edges = 0
    cache = {}
    for i in range(n):
        pi, si = verts[i]
        for j in range(i + 1, n):
            pj, sj = verts[j]
            if pi == pj: continue
            okk = True
            for a in range(3):
                for b in range(3):
                    S, T = pi[a], pj[b]
                    if f4 and bin(S & T).count('1') > 5: okk = False; break
                    key = (S, T) if S < T else (T, S)
                    if key not in cache: cache[key] = Fr(1, 39) - x(S, T)
                    if not prod_ok(cache[key], dS[S], dS[T], si[a], sj[b]): okk = False; break
                if not okk: break
            if okk: nb[i] |= 1 << j; nb[j] |= 1 << i; edges += 1
    mc, cl = max_clique(n, nb)
    return dict(corank=1, cand_float=cnt, sets=len(masks), sets_d0=sum(1 for s in masks if dS[s] == 0),
                partitions=len(parts), vertices=n, edges=edges, maxclique=mc)


def A_of(B, side):
    B = np.asarray(B, dtype=np.int64)
    G = B.T @ B if side == 't' else B @ B.T
    return (18 * np.eye(N, dtype=np.int64) + 5 - G).tolist()
