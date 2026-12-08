# Second implementation (no float, no Fractions, no code shared with cand.py/clique.py):
# A^{-1} modulo two primes; all 9-subsets via 0/1 incidence rows; partitions; compatibility; max clique.
try:  # BelowNormal priority (Windows only)
    import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)
except Exception:
    pass
import sys, itertools, numpy as np
PR = [2147483647, 2147483629]

def inv_mod(A, p):
    n = len(A); M = [[int(A[i][j]) % p for j in range(n)] + [int(i == j) for j in range(n)] for i in range(n)]
    for c in range(n):
        r = next(r for r in range(c, n) if M[r][c]); M[c], M[r] = M[r], M[c]
        iv = pow(M[c][c], p - 2, p); M[c] = [x * iv % p for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c]; M[r] = [(a - f * b) % p for a, b in zip(M[r], M[c])]
    return np.array([row[n:] for row in M], dtype=object)

def getA(tag):
    if tag.startswith('cls'):
        B = np.load(f'../data/B_cls{tag[3]}.npy').astype(np.int64)
        G = B @ B.T if tag[4] == 'd' else B.T @ B
        return 18 * np.eye(27, dtype=np.int64) + 5 - G
    F = np.load(tag + '.npy'); return (F[:, None, :] == F[None, :, :]).sum(2)

def run(tag, F4):
    A = getA(tag)
    invs = [inv_mod(A, p) for p in PR]
    tgt = [9 * pow(13, p - 2, p) % p for p in PR]
    cross = [pow(39, p - 2, p) for p in PR]
    # split each modular inverse into 16-bit halves so int64 products don't overflow
    cand = None
    for first in range(19):  # S sorted, smallest element <= 18
        rest = np.array(list(itertools.combinations(range(first + 1, 27), 8)), dtype=np.int64)
        if len(rest) == 0: continue
        X = np.zeros((len(rest), 27), dtype=np.int64); X[:, first] = 1
        np.put_along_axis(X, rest, 1, axis=1)
        ok = np.ones(len(rest), bool)
        for Ai, p, t in zip(invs, PR, tgt):
            lo = np.array([[int(v) & 0xFFFF for v in row] for row in Ai], dtype=np.int64)
            hi = np.array([[int(v) >> 16 for v in row] for row in Ai], dtype=np.int64)
            Ylo = X @ lo; Yhi = X @ hi        # entries < 9*2^16 / 9*2^15
            q = ((Ylo * X).sum(1) + ((Yhi * X).sum(1) % p) * 65536) % p
            ok &= q == t
        Xs = X[ok]
        cand = Xs if cand is None else np.vstack([cand, Xs])
    masks = [int(sum(1 << i for i in np.nonzero(r)[0])) for r in cand]
    S = set(masks); FULL = (1 << 27) - 1
    parts = sorted(set(tuple(sorted((a, b, FULL ^ a ^ b))) for a in masks for b in masks if a & b == 0 and (FULL ^ a ^ b) in S))
    def ipmod(x, y, Ai, p):
        I = [i for i in range(27) if x >> i & 1]; J = [j for j in range(27) if y >> j & 1]
        return sum(Ai[i][j] for i in I for j in J) % p
    def comp(P, Q):
        for x in P:
            for y in Q:
                if F4 and bin(x & y).count('1') > 5: return False
                if any(ipmod(x, y, Ai, p) != c for Ai, p, c in zip(invs, PR, cross)): return False
        return True
    n = len(parts)
    E = [[j for j in range(n) if j != i and comp(parts[i], parts[j])] for i in range(n)]
    # max clique by plain recursion with ordering (greedy colour bound not needed: tiny)
    nb = [set(e) for e in E]; best = 0
    def rec(size, cand_):
        nonlocal best
        best = max(best, size)
        for v in list(cand_):
            if size + len(cand_) <= best: return
            cand_ = cand_ - {v}; rec(size + 1, cand_ & nb[v])
    rec(0, set(range(n)))
    print(tag, 'F4' if F4 else 'noF4', 'cand', len(masks), 'partitions', n, 'edges', sum(map(len, E)) // 2, 'max clique', best, flush=True)

for t in sys.argv[1:]: run(t.lstrip('-'), not t.startswith('-'))
