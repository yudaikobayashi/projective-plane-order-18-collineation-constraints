# o5Ainv: local (p-adic) invariants of A = 18I+5J-B^T B vs the lattice Lambda_Y (A = Gram of an index-i sublattice of Lambda_Y).
import sys, json, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, '../brank'); from common import mkB, rk3

def vp(x, p):
    if x == 0: return 99
    x = Fr(x); v = 0; a, b = x.numerator, x.denominator
    while a % p == 0: a //= p; v += 1
    while b % p == 0: b //= p; v -= 1
    return v
def leg(a, p):  # Legendre symbol of p-adic unit a (Fraction)
    a = Fr(a); u = (a.numerator * pow(a.denominator, -1, p)) % p
    return 1 if pow(u, (p - 1) // 2, p) == 1 else -1
def jordan(A, p):
    """odd p: Z_p-diagonalise; return {k: (rank, eps)} where eps = Legendre of product of units of the p^k block."""
    M = [[Fr(int(x)) for x in row] for row in A]; n = len(M); out = {}
    idx = list(range(n))
    while idx:
        best = None
        for a in idx:
            for b in idx:
                v = vp(M[a][b], p)
                if best is None or v < best[0] or (v == best[0] and a == b and best[1] != best[2]): best = (v, a, b)
        v, a, b = best
        if v == 99:  # zero block (singular)
            out.setdefault('zero', [0, 1]); out['zero'][0] += len(idx); break
        if a != b:
            if vp(M[a][a], p) == v: b = a
            elif vp(M[b][b], p) == v: a = b
            else:  # e_a += e_b
                for t in range(n): M[a][t] += M[b][t]
                for t in range(n): M[t][a] += M[t][b]
                b = a
        d = M[a][a]; r = [M[a][t] for t in range(n)]
        for s in idx:
            if s == a or r[s] == 0: continue
            f = r[s] / d
            for t in idx: M[s][t] -= f * r[t]
        idx.remove(a)
        k = vp(d, p); u = d / Fr(p) ** k
        e = out.setdefault(k, [0, 1]); e[0] += 1; e[1] *= leg(u, p)
    return {k: tuple(v) for k, v in sorted(out.items(), key=lambda kv: str(kv[0]))}
def det_int(A):
    M = [[Fr(int(x)) for x in row] for row in A]; n = len(M); d = Fr(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None: return 0
        if p != c: M[c], M[p] = M[p], M[c]; d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            if M[r][c] != 0:
                f = M[r][c] / M[c][c]; M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return int(d)
def snf(A):
    """elementary divisors (non-1) of integer matrix A."""
    M = [[int(x) for x in row] for row in A]; n = len(M); m = len(M[0]); divs = []
    t = 0
    while t < min(n, m):
        nz = [(abs(M[i][j]), i, j) for i in range(t, n) for j in range(t, m) if M[i][j]]
        if not nz: break
        _, i, j = min(nz); M[t], M[i] = M[i], M[t]
        for row in M: row[t], row[j] = row[j], row[t]
        while True:
            done = True
            for i in range(t + 1, n):
                if M[i][t]:
                    q = M[i][t] // M[t][t]; M[i] = [a - q * b for a, b in zip(M[i], M[t])]
                    if M[i][t]: done = False
            for j in range(t + 1, m):
                if M[t][j]:
                    q = M[t][j] // M[t][t]
                    for row in M: row[j] -= q * row[t]
                    if M[t][j]: done = False
            if done:
                bad = [(i, j) for i in range(t + 1, n) for j in range(t + 1, m) if M[i][j] % M[t][t]]
                if not bad: break
                i, j = bad[0]; M[t] = [a + b for a, b in zip(M[t], M[i])]; continue
            nz = [(abs(M[i][j]), i, j) for i in range(t, n) for j in range(t, m) if M[i][j] and (i == t or j == t)]
            _, i, j = min(nz); M[t], M[i] = M[i], M[t]
            for row in M: row[t], row[j] = row[j], row[t]
        divs.append(abs(M[t][t])); t += 1
    return [d for d in divs if d != 1] + [0] * (min(n, m) - t)
def rkp(A, p):
    M = [[int(x) % p for x in row] for row in A]; r = 0; n = len(M); m = len(M[0])
    for c in range(m):
        piv = next((i for i in range(r, n) if M[i][c]), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]; iv = pow(M[r][c], -1, p); M[r] = [x * iv % p for x in M[r]]
        for i in range(n):
            if i != r and M[i][c]: f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        r += 1
    return r
def LambdaY():
    V = []
    for L in range(13):
        for s in (1, 2):
            v = np.zeros(39, int); v[3 * L + s] = 1; v[3 * L] = -1; V.append(v)
    v = np.zeros(39, int); v[0::3] = 1; V.append(v)
    V = np.array(V); return V @ V.T
def Amat(B): return 18 * np.eye(27, dtype=np.int64) + 5 - B.T @ B
def report(tag, A):
    d = det_int(A)
    if d == 0: print(tag, 'singular'); return
    i2 = Fr(d, 3 ** 12 * 13)
    print(f'{tag}: det=3^{vp(d,3)}*13^{vp(d,13)}*rest  i^2={i2}  rk3(A)={rkp(A,3)} rk13={rkp(A,13)}  snf={snf(A)}')
    print('   J3', jordan(A, 3), ' J13', jordan(A, 13))
if __name__ == '__main__':
    report('LambdaY', LambdaY())
