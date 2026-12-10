"""Bose-Connor type rational condition for a symmetric transversal design STD_lam[lam*g; g].
N N^T = k^2 E0 + k E2 (k = lam*g, E2 = projection onto the class-sum-zero space, dim D = k(g-1)).
N^T is injective on range(E0+E2) with image the block-side range(E0'+E2'); Witt cancellation of
the <k*g> part gives F ~ k F, F = std form on the class-sum-zero space = G_g^{(+)k}, d(F) = g^k.
Scaling: c(kF) = c(F) (k,k)^{D(D-1)/2} (k,d)^{D-1}.  So necessary: (k,k)^{C(D,2)} (k,g^k)^{D-1} = 1 at every p."""
from sympy import factorint
def hilbert(a, b, p):
    # a, b nonzero integers, p prime (2 allowed)
    def split(x):
        e = 0
        while x % p == 0: x //= p; e += 1
        return e, x
    al, u = split(a); be, v = split(b)
    if p != 2:
        eps = (p - 1) // 2
        leg = lambda x: 1 if pow(x % p, (p - 1) // 2, p) == 1 else -1
        s = (-1) ** (al * be * eps)
        return s * (leg(u) ** be) * (leg(v) ** al)
    e = lambda x: ((x - 1) // 2) % 2
    w = lambda x: ((x * x - 1) // 8) % 2
    u %= 8; v %= 8
    return (-1) ** ((e(u) * e(v) + al * w(v) + be * w(u)) % 2)
def ok(lam, g):
    k = lam * g; D = k * (g - 1); d = g ** k
    primes = set(factorint(k)) | set(factorint(g)) | {2}
    bad = []
    for p in sorted(primes):
        val = hilbert(k, k, p) ** ((D * (D - 1) // 2) % 2) * hilbert(k, d, p) ** ((D - 1) % 2)
        if val != 1: bad.append(p)
    return bad
if __name__ == "__main__":
    print("controls (exist): STD_l[2l;2] l=1,2,4; STD_l[3l;3] l=1..4,6; N12=STD_3[12;4]; STD_4[16;4]; STD_5[25;5]? (GH(5,5))")
    for lam, g in [(1,2),(2,2),(4,2),(1,3),(2,3),(3,3),(4,3),(6,3),(3,4),(4,4),(1,5),(5,5)]:
        print(f"  STD_{lam}[{lam*g};{g}] bad primes {ok(lam,g)}")
    print("known nonexistent: Hadamard order 2l, l odd>1 = STD_l[2l;2]; STD_5[15;3] (Suetake preprint)")
    for lam, g in [(3,2),(5,2),(5,3)]:
        print(f"  STD_{lam}[{lam*g};{g}] bad primes {ok(lam,g)}")
    print("lam = 3 (order-3 elation quotients, n = 3g):")
    for g in range(2, 16):
        print(f"  g={g} n={3*g}: bad primes {ok(3,g)}")
