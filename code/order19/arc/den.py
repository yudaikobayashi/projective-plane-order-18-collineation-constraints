"""Positive control (written from scratch): PG(2,16) = GF(256) u line at infinity, sigma = multiplication by an element
of order 17 (fixes P = 0 and the line at infinity, regular on it).  Denniston arcs {z : N(z) in H} (H additive subgroup
of GF(16), N(z) = z^17) are sigma-invariant maximal arcs of degree |H| through P (|H| = 2: regular hyperoval).
Writes the base class in av.exe's format and the real columns, for D = 2, 4, 8.
usage: python den.py outdir"""
import sys, itertools, os
out = sys.argv[1]
POLY = 0x11D  # x^8+x^4+x^3+x^2+1, primitive
exp = [0] * 510; log = [0] * 256; x = 1
for i in range(255):
    exp[i] = x; log[x] = i; x <<= 1
    if x & 0x100: x ^= POLY
for i in range(255, 510): exp[i] = exp[i - 255]
def mul(a, b): return 0 if a == 0 or b == 0 else exp[log[a] + log[b]]
def pw(a, e): return 0 if a == 0 else exp[(log[a] * e) % 255]
F16 = [0] + [exp[17 * k] for k in range(15)]
assert all(pw(a, 16) == a for a in F16)
g = exp[1]; om = exp[15]  # order 17
assert pw(om, 17) == 1 and om != 1
# points: affine z (0..255) -> id z ; infinity direction class j (z ~ g^j, j mod 17) -> id 256+j
def dirc(b): return 256 + log[b] % 17
lines = set()
for b in range(1, 256):
    for a in range(256):
        L = frozenset([a ^ mul(l, b) for l in F16] + [dirc(b)]); lines.add(L)
lines.add(frozenset(range(256, 273)))
lines = list(lines); assert len(lines) == 273 and all(len(L) == 17 for L in lines)
# plane check: every pair of points on exactly one line
cnt = {}
for L in lines:
    for u, v in itertools.combinations(sorted(L), 2): cnt[(u, v)] = cnt.get((u, v), 0) + 1
assert len(cnt) == 273 * 272 // 2 and set(cnt.values()) == {1}
def sig(P, t=1):
    for _ in range(t % 17):
        P = mul(om, P) if P < 256 else 256 + (P - 256 + 15) % 17
    return P
N = lambda z: pw(z, 17)
# m_0 = GF(16) u {x_0}, x_0 = dirc(1) = 256. Orbit c <-> value N(z_c), z_c in GF(16)^*; (c,t) = om^t z_c, x_t = sig^t(x_0)
x0 = 256; m0 = frozenset(F16 + [x0]); assert m0 in set(lines)
zc = sorted(F16[1:])
assert len({N(z) for z in zc}) == 15
lineset = set(lines)
for Dg in (2, 4, 8):
    # additive subgroup H of order Dg spanned by first log2(Dg) elements of a fixed basis of GF(16)
    basis = [1, exp[17], exp[34], exp[51]]
    H = {0}
    for bb in basis[: {2: 1, 4: 2, 8: 3}[Dg]]: H |= {h ^ bb for h in H}
    A = {z for z in range(256) if N(z) in H}
    assert len(A) == (Dg - 1) * 17 + 1
    for L in lines: assert len(L & A) in (0, Dg), len(L & A)
    assert {sig(z) for z in A} == A
    arcO = [z for z in zc if N(z) in H and z != 0]; othO = [z for z in zc if N(z) not in H]
    order = arcO + othO  # orbit index a: 0..Dg-2 arc, then others
    coord = {}
    for c, z in enumerate(order):
        for t in range(17): coord[mul(pw(om, t), z)] = (c, t)
    # line orbit reps: lines through x_0 other than m_0 and l_inf
    reps = [L for L in lines if x0 in L and L != m0 and not L >= set(range(256, 273))]
    assert len(reps) == 15
    sec = [L for L in reps if L & A]
    ext = [L for L in reps if not (L & A)]
    assert len(sec) == (Dg - 1) * 16 // Dg
    with open(os.path.join(out, f'den16_D{Dg}.txt'), 'w') as f:
        f.write(f'17 {Dg}\n')
        for L in sec:
            f.write(' '.join(f'{coord[z][0]},{coord[z][1]}' for z in sorted(L & A, key=lambda z: coord[z])) + '\n')
    # real columns: for non-arc orbit c, S_kc over secant rows
    with open(os.path.join(out, f'den16_D{Dg}_cols.txt'), 'w') as f:
        for c in range(Dg - 1, 15):
            row = []
            for L in sec:
                row.append(sorted(coord[z][1] for z in L if z < 256 and z in coord and coord[z][0] == c))
            f.write(' '.join('[' + ' '.join(map(str, r)) + ' ]' for r in row) + '\n')
    print('D', Dg, 'arc ok, secant rows', len(sec), 'external rows', len(ext))
