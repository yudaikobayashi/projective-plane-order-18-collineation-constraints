"""Point orders: gen.c order (mine) and o19rK/pg.h order (PG(3,3)); helpers to map multisets / K matrices to classes."""
import itertools
import numpy as np


def my_points(R):
    P = []
    for c in range(1, 3**R):
        v = [(c // 3**i) % 3 for i in range(R)]
        f = next(x for x in v if x)
        if f == 1:
            P.append(tuple(v))
    return P


def norm(v):
    v = [x % 3 for x in v]
    f = next((x for x in v if x), 0)
    if f == 0:
        return None
    return tuple((x * f) % 3 for x in v)   # f^-1 = f in F3


def pgh_points():
    P = []
    for c in range(1, 81):
        v = [c % 3, (c // 3) % 3, (c // 9) % 3, (c // 27) % 3]
        f = next(x for x in v if x)
        if f == 1:
            P.append(tuple(v))
    E = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    ordr = [P.index(e) for e in E]
    for pss in range(3):
        for i, v in enumerate(P):
            if i in ordr:
                continue
            cl = 0 if (v[2] == 0 and v[3] == 0) else (1 if v[3] == 0 else 2)
            if cl == pss:
                ordr.append(i)
    return [P[i] for i in ordr]


def rank3(M):
    M = np.array(M) % 3
    r = 0
    R_, C = M.shape
    for c in range(C):
        p = next((i for i in range(r, R_) if M[i, c]), None)
        if p is None:
            continue
        M[[r, p]] = M[[p, r]]
        M[r] = (M[r] * M[r, c]) % 3
        for i in range(R_):
            if i != r and M[i, c]:
                M[i] = (M[i] - M[i, c] * M[r]) % 3
        r += 1
    return r


def col_points(K):
    """K mod 3 = X Phi^T with X = first independent columns; returns phi_j (coordinates) and rank."""
    M = np.array(K) % 3
    n = M.shape[1]
    basis = []
    for j in range(n):
        if rank3(M[:, basis + [j]]) > len(basis):
            basis.append(j)
    X = M[:, basis]
    r = len(basis)
    table = {tuple((X @ np.array(c)) % 3): c for c in itertools.product(range(3), repeat=r)}
    return [table[tuple(M[:, j])] for j in range(n)], r


def multiset_line(phis, R):
    P = my_points(R)
    idx = {p: i for i, p in enumerate(P)}
    m = [0] * len(P)
    for f in phis:
        m[idx[norm(f)]] += 1
    return ','.join(map(str, m))
