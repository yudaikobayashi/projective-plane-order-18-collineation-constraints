"""Second implementation: diagonalise F = (sum-zero form on Q^g)^{+k} explicitly as <i(i+1)>, i=1..g-1, repeated k times,
and compare Hasse invariants c(F), c(kF) directly as products of Hilbert symbols over all pairs (squarefree parts)."""
from sympy import factorint
from hasse import hilbert
def sqf(x):
    s = 1
    for p, e in factorint(x).items():
        if e % 2: s *= p
    return s
def hasse(diag, p):
    # c = prod_{i<j} (a_i, a_j); only squarefree classes matter; count multiplicities
    from collections import Counter
    C = Counter(sqf(a) for a in diag); keys = list(C); r = 1
    for i, a in enumerate(keys):
        m = C[a]
        if (m * (m - 1) // 2) % 2: r *= hilbert(a, a, p)
        for b in keys[i+1:]:
            if (m * C[b]) % 2: r *= hilbert(a, b, p)
    return r
for lam, g in [(3,3),(3,4),(3,5),(3,6),(3,7),(3,8),(3,9),(5,3),(3,2)]:
    k = lam * g; F = [i*(i+1) for i in range(1, g)] * k; kF = [k*a for a in F]
    ps = sorted(set(factorint(k)) | set(factorint(g)) | {2} | {p for a in F for p in factorint(a)})
    bad = [p for p in ps if hasse(F, p) != hasse(kF, p)]
    print(f"STD_{lam}[{k};{g}]: primes where c(F) != c(kF): {bad}")
