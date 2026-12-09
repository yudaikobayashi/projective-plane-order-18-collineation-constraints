"""hist_R{R}.txt (distribution of (n1, n2) = #points of PG(R-1,3) with q = 1 / q = 2 over ALL quadratic forms q on F3^R)
from the classification of quadratic forms (rank k, discriminant class), instead of fourier.c's 3^(R(R+1)/2) loop.
#forms of rank k, class d = gbin(R, k) * |GL(k,3)| / |O(Q_d)|; values from brute force on F3^k (radical multiplies by 3^(R-k)).
Checks: total = 3^(R(R+1)/2); for R <= 5 the output equals fourier.c's hist files.   usage: python histform.py R [out]"""
import sys, itertools
from collections import Counter
q = 3
def gbin(n, k):
    a = b = 1
    for i in range(k): a *= q**(n - i) - 1; b *= q**(i + 1) - 1
    return a // b
def gl(k):
    g = 1
    for i in range(k): g *= q**k - q**i
    return g
def vals(k, d):  # counts of q(v)=0,1,2 over F3^k for diag(1,..,1,d)
    c = Counter()
    for v in itertools.product(range(3), repeat=k):
        s = sum(x * x for x in v[:-1]) + d * v[-1] * v[-1] if k else 0
        c[s % 3] += 1
    return c
def orth(k, c0):
    if k == 0: return 1
    if k % 2:
        m = k // 2; o = 2 * q**(m * m)
        for i in range(1, m + 1): o *= q**(2 * i) - 1
        return o
    m = k // 2
    eps = (c0 - q**(2 * m - 1)) // (q**m - q**(m - 1)); assert eps in (1, -1) and c0 == q**(2*m-1) + eps*(q**m - q**(m-1))
    o = 2 * q**(m * (m - 1)) * (q**m - eps)
    for i in range(1, m): o *= q**(2 * i) - 1
    return o
def hist(R):
    H = Counter(); tot = 0
    for k in range(R + 1):
        for d in ((1,) if k == 0 else (1, 2)):
            c = vals(k, d) if k else Counter({0: 1})
            nf = gbin(R, k) * gl(k) // orth(k, c[0]); tot += nf
            r = q**(R - k)
            n1, n2 = c[1] * r // 2, c[2] * r // 2
            H[(n1, n2)] += nf
    assert tot == q**(R * (R + 1) // 2), (tot, q**(R*(R+1)//2))
    return H
if __name__ == '__main__':
    R = int(sys.argv[1]); H = hist(R); np_ = (q**R - 1) // 2
    lines = [f'np {np_} D {R*(R+1)//2}'] + [f'{a} {b} {H[(a, b)]}' for a, b in sorted(H)]
    out = sys.argv[2] if len(sys.argv) > 2 else None
    if out: open(out, 'w').write('\n'.join(lines) + '\n')
    else: print('\n'.join(lines))
