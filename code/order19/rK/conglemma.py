"""Check Lemma Cong / Anti on all known valid K (o19Klist classes.json, both K and K^T):
congruent rows (K_a = K_b mod 3) only of residue types (9,0),(12,0),(9,3); anti-congruent only (9,3)-(9,6) or (9,0)-(9,9)."""
import os, json, numpy as np, itertools, collections
from common import valid
known = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'known', 'classes.json')))
def typ(r): r = r % 3; return (int((r > 0).sum()), int((r == 2).sum()))
cc = collections.Counter(); ac = collections.Counter(); maxmult = collections.Counter()
for k in known:
    K = np.array([[int(c) for c in k['rep'][17*i:17*i+17]] for i in range(17)]); assert valid(K)
    for M in (K, K.T):
        for a, b in itertools.combinations(range(17), 2):
            if ((M[a] - M[b]) % 3 == 0).all(): cc[typ(M[a])] += 1
            if ((M[a] + M[b]) % 3 == 0).all(): ac[tuple(sorted([typ(M[a]), typ(M[b])]))] += 1
        res = collections.Counter()
        for r in M:
            v = tuple(r % 3); nz = next(x for x in v if x); v = v if nz == 1 else tuple((2*x) % 3 for x in v); res[v] += 1
        maxmult[(max(res.values()), k['has29'])] += 1
print('congruent pair types', dict(cc)); print('anti pair types', dict(ac)); print('max proj mult (mult, has29)', dict(maxmult))
