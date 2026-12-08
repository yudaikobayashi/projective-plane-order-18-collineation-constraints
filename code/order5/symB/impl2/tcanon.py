# invariance test of canonical form under random structural transformations (own formula)
import prio, sys, numpy as np
from grp import group, buildB
from canonpy import canon
name = sys.argv[1]; add, neg, auts, chars = group(name)
W = np.load('words_%s.npy' % name); raw = np.load('raw_%s.npy' % name)
rng = np.random.default_rng(1)
sel = raw[rng.choice(len(raw), 300)]
T0 = W[sel].reshape(-1, 81)
T1 = []
for tr in sel:
    a = auts[rng.integers(len(auts))]; s = rng.permutation(3); p = rng.permutation(3)
    c = rng.integers(9, size=3); d = rng.integers(9, size=3)
    nw = np.zeros((3, 3, 9), dtype=np.int8)
    for i in range(3):
        for j in range(3):
            for x in range(9):
                # b'_{s i, p j}(a(x) + c_j - d_i) = b_ij(x)
                nw[s[i], p[j], add[add[a[x], c[j]], neg[d[i]]]] = W[tr[i]][9 * j + x]
    T1.append(nw.reshape(81))
    # check B' really is a row/column permutation of B
    B = buildB([W[t] for t in tr], add, neg); B2 = buildB([nw[i].reshape(27) for i in range(3)], add, neg)
    rp = [9 * s[i] + add[a[g], d[i]] for i in range(3) for g in range(9)]
    cp = [9 * p[j] + add[a[h], c[j]] for j in range(3) for h in range(9)]
    assert (B2[np.ix_(rp, cp)] == B).all()
C0 = canon(name, T0); C1 = canon(name, np.array(T1))
print(name, 'invariant:', (C0 == C1).all(), 'distinct among 300:', len(set(map(tuple, C0))))
