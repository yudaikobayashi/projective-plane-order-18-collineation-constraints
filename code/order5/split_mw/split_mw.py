# Independent re-check of bin519 f5span claim.
# Setup: Chat = extended binary code of a plane of order 18, Type II [344,172,20].
# sigma of order 5 fixes pi0 = PG(2,3) (13 pts) and inf; 330 other points in 66 orbits of size 5.
# F = Chat^sigma; pi(F) in F2^(13+1+66) is self-dual (Huffman), weight in Chat = a + e + 5b.
# Split MacWilliams over (13 | 1 | 66) blocks: sum_t K_a'(a)K_e'(e)K_b'(b) B_t = 2^40 B_t'.
# Hypothesis H(W): every invariant word with weight w, 20<=w<=W, is a sum of pi0-lines
# (and, via all-ones in F, every word with weight >= 344-W is a complement of such).
import sys, itertools
from math import comb
from fractions import Fraction
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ, QQ, GF

def kraw(k, x, n):
    return sum((-1)**j * comb(x, j) * comb(n - x, k - j) for j in range(0, k + 1))

# ---- sanity: split MacWilliams on extended Golay [24,12] split (7,1,16) ----
def golay_check():
    g = [1,0,1,0,1,1,1,0,0,0,1,1]  # x^11+x^9+x^7+x^6+x^5+x+1 (coeffs low->high)
    rows = []
    for s in range(12):
        v = [0]*23
        for i, c in enumerate(g):
            if c: v[i+s] = 1
        v.append(sum(v) % 2)
        rows.append(v)
    blocks = [(0,7),(7,8),(8,24)]
    cnt = {}
    for m in range(1 << 12):
        v = [0]*24
        for i in range(12):
            if m >> i & 1:
                v = [x ^ y for x, y in zip(v, rows[i])]
        assert sum(v) % 4 == 0
        t = tuple(sum(v[a:b]) for a, b in blocks)
        cnt[t] = cnt.get(t, 0) + 1
    ns = [7, 1, 16]
    for tp in itertools.product(*(range(n+1) for n in ns)):
        s = sum(c * kraw(tp[0], t[0], 7) * kraw(tp[1], t[1], 1) * kraw(tp[2], t[2], 16) for t, c in cnt.items())
        assert s == 2**12 * cnt.get(tp, 0), tp
    print("golay split-MacWilliams sanity: OK")

# ---- pi0 = PG(2,3) via planar difference set {0,1,3,9} mod 13 ----
D = [0, 1, 3, 9]
L = [frozenset((d + i) % 13 for d in D) for i in range(13)]
assert all(len(L[i] & L[j]) == 1 for i in range(13) for j in range(i+1, 13))
span = {}
for S in range(1 << 13):
    pts = set(); k = 0
    for j in range(13):
        if S >> j & 1:
            pts ^= L[j]; k += 1
    # extended line = 4 pts of pi0 + inf + 3 disjoint orbits (fixed lines meet only inside pi0)
    t = (len(pts), k % 2, 3 * k)
    span[t] = span.get(t, 0) + 1

nf, ne, no = 13, 1, 66
N = nf + ne + 5 * no
assert N == 344
types = [(a, e, b) for a in range(nf+1) for e in range(2) for b in range(no+1) if (a + e + 5*b) % 4 == 0]
wt = lambda t: t[0] + t[1] + 5*t[2]
cpl = lambda t: (nf - t[0], 1 - t[1], no - t[2])
idx = {t: i for i, t in enumerate(types)}
nT = len(types)

def build(W):
    rows = []  # each row: coefficients over types + rhs (last)
    # MacWilliams
    for tp in types:
        r = [kraw(tp[0], t[0], nf) * kraw(tp[1], t[1], ne) * kraw(tp[2], t[2], no) for t in types]
        r[idx[tp]] -= 2**40
        rows.append(r + [0])
    def fix(t, val):
        r = [0]*(nT+1); r[idx[t]] = 1; r[-1] = val; rows.append(r)
    for t in types:
        # complement symmetry (all-ones in F)
        if t < cpl(t):
            r = [0]*(nT+1); r[idx[t]] = 1; r[idx[cpl(t)]] = -1; rows.append(r)
        w = wt(t)
        if w == 0: fix(t, 1)
        elif w == N: fix(t, 1)
        elif w < 20 or N - w < 20: fix(t, 0)
        elif W is not None and w <= W: fix(t, span.get(t, 0))
        elif W is not None and N - w <= W: fix(t, span.get(cpl(t), 0))
    return rows

def rank_mod(rows, p, cols):
    M = DomainMatrix([[ZZ(x) for x in r[:cols]] for r in rows], (len(rows), cols), ZZ).convert_to(GF(p))
    return M.rank()

def status(W):
    rows = build(W)
    A = DomainMatrix([[QQ(x) for x in r[:-1]] for r in rows], (len(rows), nT), QQ)
    Ab = DomainMatrix([[QQ(x) for x in r] for r in rows], (len(rows), nT+1), QQ)
    ra, rab = A.rank(), Ab.rank()
    return ra, rab

if __name__ == "__main__":
    golay_check()
    print("span types (a,e,b): count ->", sorted(((wt(t), t, c) for t, c in span.items())))
    print("types", nT)
    for W in [None] + [int(x) for x in sys.argv[1:]]:
        ra, rab = status(W)
        print(f"W={W}: rank A={ra}, rank [A|b]={rab}, free={nT-ra}, {'INCONSISTENT' if rab > ra else 'consistent'}", flush=True)
