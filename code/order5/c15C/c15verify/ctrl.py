# positive controls for vlib: A = Y Y^T from words F with (F1) (random, and t-equivariant), true 13 partitions must form a clique.
# usage: python ctrl.py [nrand] [nequi]   -> ctrl.json
import sys, os, json, random, time, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, ".."); import _prio; _prio.below_normal()
import vlib
from vlib import rational_kernel

def Y_of(F):
    Y = np.zeros((27, 39), dtype=np.int64)
    for e in range(27):
        for L in range(13): Y[e, 3 * L + F[e][L]] = 1
    return Y

def true_parts(F):
    ps = []
    for L in range(13):
        ms = [sum(1 << e for e in range(27) if F[e][L] == s) for s in range(3)]
        ps.append(tuple(sorted(ms)))
    return ps

def f4_ok(F):
    ps = true_parts(F)
    return all(bin(a & b).count('1') <= 5 for i in range(13) for j in range(i + 1, 13) for a in ps[i] for b in ps[j])

def rand_F(rng):
    F = [[0] * 13 for _ in range(27)]
    for L in range(13):
        lab = [0] * 9 + [1] * 9 + [2] * 9; rng.shuffle(lab)
        for e in range(27): F[e][L] = lab[e]
    return F

def rand_F4(rng):
    # random (F1) words with (F4): coordinates added one at a time, rejected if some |S cap T| > 5
    sets = []; F = [[0] * 13 for _ in range(27)]
    L = 0
    while L < 13:
        lab = [0] * 9 + [1] * 9 + [2] * 9; rng.shuffle(lab)
        ms = [sum(1 << e for e in range(27) if lab[e] == s) for s in range(3)]
        if all(bin(a & b).count('1') <= 5 for a in ms for b in sets):
            sets += ms
            for e in range(27): F[e][L] = lab[e]
            L += 1
    return F

def corank_float(F):
    Y = Y_of(F); return 27 - np.linalg.matrix_rank((Y @ Y.T).astype(float))

def singular_F(rng, start, keep_f4=False):
    # random label swaps inside one coordinate (keeps (F1)) until corank 1 (float rank, confirmed exactly later)
    F = [r[:] for r in start]
    m = corank_float(F)
    for it in range(20000):
        if m == 1: return F
        L = rng.randrange(13); a, b = rng.sample(range(27), 2)
        if F[a][L] == F[b][L]: continue
        F[a][L], F[b][L] = F[b][L], F[a][L]
        m2 = corank_float(F)
        if 1 <= m2 <= m and (not keep_f4 or f4_ok(F)): m = m2
        else: F[a][L], F[b][L] = F[b][L], F[a][L]
    return None

def equi_F(rng):
    # words e = 3*o + c (9 orbits of t), f_{3o+c}(L) = f_{3o}(L) + c (mod 3): (F1) automatic
    F = [[0] * 13 for _ in range(27)]
    for o in range(9):
        base = [rng.randrange(3) for _ in range(13)]
        for c in range(3):
            for L in range(13): F[3 * o + c][L] = (base[L] + c) % 3
    return F

def run(F, kind):
    A = (Y_of(F) @ Y_of(F).T).tolist()
    f4 = f4_ok(F)
    tp = set(true_parts(F))
    corank = len(rational_kernel(A))
    if corank == 0:
        r = vlib.crit_regular(A, f4=True); r0 = vlib.crit_regular(A, f4=False)
        cl = set(r0['clique'])
        return dict(kind=kind, corank=0, F4=f4, maxclique_f4=r['maxclique'], maxclique_nof4=r0['maxclique'],
                    clique_is_true=(cl == tp) if r0['maxclique'] == 13 else None)
    if corank == 1:
        r = vlib.crit_singular(A, f4=True); r0 = vlib.crit_singular(A, f4=False)
        return dict(kind=kind, corank=1, F4=f4, maxclique_f4=r['maxclique'], maxclique_nof4=r0['maxclique'])
    return dict(kind=kind, corank=corank)

if __name__ == '__main__':
    nr = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    ne = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    rng = random.Random(20261209)
    res = []
    for i in range(nr): res.append(run(rand_F(rng), 'random'))
    for i in range(nr): res.append(run(rand_F4(rng), 'random_F4'))
    for i in range(ne):
        F = singular_F(rng, equi_F(rng))
        if F is not None: res.append(run(F, 'singular_from_equivariant'))
    Q = [[int(c) for c in l.strip()] for l in open('../../conjQ/Q_counterexample.txt') if l.strip()]
    assert len(Q) == 27 and f4_ok(Q)
    for i in range(ne):
        F = singular_F(rng, Q, keep_f4=True)
        if F is not None: res.append(run(F, 'singular_F4'))
    json.dump(res, open('ctrl.json', 'w'), indent=0)
    from collections import Counter
    print(Counter((r['kind'], r['corank'], r.get('F4'), r.get('maxclique_f4'), r.get('maxclique_nof4')) for r in res))
