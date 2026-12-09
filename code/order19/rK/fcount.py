"""Independent count (character sum) of Gram-0 multisets, then Mobius (Gaussian binomials) -> spanning count S_R(N),
and orbit-sum target |PGL(R,3)| classes check.  usage: python fcount.py R N  -> prints N_R(N), S_R(N)"""
import sys
from math import comb
from functools import lru_cache
# Z[w] arithmetic: (a,b) = a + b w, w^2 = -1 - w
def mul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)
def add(x, y): return (x[0]+y[0], x[1]+y[1])
W = [(1, 0), (0, 1), (-1, -1)]
@lru_cache(None)
def hist(R):
    out = []
    for l in open(f'hist_R{R}.txt'):
        if l.startswith('np'): np_ = int(l.split()[1]); continue
        a, b, c = map(int, l.split()); out.append((np_ - a - b, a, b, c))
    return out
def ser(n, k, N):  # coeffs of (1 - w^k z)^{-n} up to z^N
    return [ (comb(n+i-1, i) if n else (1 if i == 0 else 0)) for i in range(N+1)], k
def N_R(R, N):
    if R == 0: return 1 if N == 0 else 0
    tot = (0, 0)
    for n0, n1, n2, c in hist(R):
        s = (0, 0)
        for b in range(N+1):
            for cc in range(N+1-b):
                a = N - b - cc
                coef = (comb(n0+a-1, a) if n0 else (a == 0)) * (comb(n1+b-1, b) if n1 else (b == 0)) * (comb(n2+cc-1, cc) if n2 else (cc == 0))
                if coef: s = add(s, mul((coef, 0), W[(b + 2*cc) % 3]))
        tot = add(tot, mul(s, (c, 0)))
    D = 3**(R*(R+1)//2)
    assert tot[1] == 0 and tot[0] % D == 0, tot
    return tot[0] // D
def gbin(n, k, q=3):
    num = den = 1
    for i in range(k):
        num *= q**(n-i) - 1; den *= q**(i+1) - 1
    return num // den
@lru_cache(None)
def S(R, N):
    return N_R(R, N) - sum(gbin(R, k) * S(k, N) for k in range(R))
def pgl(R):
    g = 1
    for i in range(R): g *= 3**R - 3**i
    return g // 2
if __name__ == '__main__':
    R, N = int(sys.argv[1]), int(sys.argv[2])
    print('N_R', N_R(R, N), 'S_R', S(R, N), '|PGL|', pgl(R))
