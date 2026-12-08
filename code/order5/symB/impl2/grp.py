# groups of order 9: element index x in 0..8. Z9: x mod 9. Z3^2: x = 3a+b.
import numpy as np, itertools

def group(name):
    if name == 'Z9':
        add = np.array([[(x + y) % 9 for y in range(9)] for x in range(9)])
        auts = [[(u * x) % 9 for x in range(9)] for u in (1, 2, 4, 5, 7, 8)]
        w = np.exp(2j * np.pi / 9)
        chars = np.array([[w ** ((k * x) % 9) for x in range(9)] for k in range(9)])
    else:
        def v(x): return (x // 3, x % 3)
        def e(a, b): return 3 * (a % 3) + (b % 3)
        add = np.array([[e(v(x)[0] + v(y)[0], v(x)[1] + v(y)[1]) for y in range(9)] for x in range(9)])
        auts = []
        for m in itertools.product(range(3), repeat=4):
            a, b, c, d = m
            if (a * d - b * c) % 3 == 0: continue
            auts.append([e(a * v(x)[0] + b * v(x)[1], c * v(x)[0] + d * v(x)[1]) for x in range(9)])
        w = np.exp(2j * np.pi / 3)
        chars = np.array([[w ** ((k // 3 * v(x)[0] + k % 3 * v(x)[1]) % 3) for x in range(9)] for k in range(9)])
    neg = np.array([list(add[x]).index(0) for x in range(9)])
    # sanity: auts are automorphisms, chars are homomorphisms
    for a in auts:
        assert sorted(a) == list(range(9))
        assert all(a[add[x, y]] == add[a[x], a[y]] for x in range(9) for y in range(9))
    for k in range(9):
        assert all(abs(chars[k, add[x, y]] - chars[k, x] * chars[k, y]) < 1e-12 for x in range(9) for y in range(9))
    return add, neg, np.array(auts), chars

def buildB(words, add, neg):
    """words: 3 arrays of length 27 (word i = (b_i0,b_i1,b_i2), block j at 9j..9j+8). B[(i,g),(j,h)] = b_ij(h-g)."""
    B = np.zeros((27, 27), dtype=np.int64)
    for i in range(3):
        for g in range(9):
            for j in range(3):
                for h in range(9):
                    B[9 * i + g, 9 * j + h] = words[i][9 * j + add[h, neg[g]]]
    return B
