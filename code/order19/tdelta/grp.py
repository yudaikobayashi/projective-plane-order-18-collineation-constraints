# PGammaL(2,16) on PG(1,16), built independently. Points 0..15 = F16 (poly x^4+x+1, ints as bit vectors), 16 = infinity.
def fmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1
        a <<= 1
        if a & 16: a ^= 0b10011
    return r
INF = 16
INV = [0] * 16
for a in range(1, 16):
    for b in range(1, 16):
        if fmul(a, b) == 1: INV[a] = b

def mobius(a, b, c, d, s):
    # u -> (a u^(2^s) + b)/(c u^(2^s) + d)
    p = []
    for u in range(17):
        if u == INF:
            num, den = a, c
        else:
            v = u
            for _ in range(s): v = fmul(v, v)
            num, den = fmul(a, v) ^ b, fmul(c, v) ^ d
        if den == 0: p.append(INF)
        else: p.append(fmul(num, INV[den]))
    return tuple(p)

def compose(p, q):  # (p*q)(u) = p(q(u))
    return tuple(p[x] for x in q)

def inverse(p):
    r = [0] * 17
    for i, x in enumerate(p): r[x] = i
    return tuple(r)

ID = tuple(range(17))

def build():
    pgl = set()
    for a in range(16):
        for b in range(16):
            for c in range(16):
                for d in range(16):
                    if fmul(a, d) ^ fmul(b, c):
                        pgl.add(mobius(a, b, c, d, 0))
    frob = mobius(1, 0, 0, 1, 1)
    pgaml = set(pgl)
    f = ID
    for _ in range(3):
        f = compose(frob, f)
        pgaml |= {compose(g, f) for g in pgl}
    assert len(pgl) == 4080 and len(pgaml) == 16320
    # closure check
    import random
    L = list(pgaml)
    for _ in range(2000):
        assert compose(random.choice(L), random.choice(L)) in pgaml
    return pgl, pgaml

def is_der(p):
    return all(p[i] != i for i in range(17))
