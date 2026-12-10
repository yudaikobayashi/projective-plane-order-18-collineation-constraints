"""In-cube symmetry breaking for level-2 cubes (rows A,B fixed by big-cell skeletons).
H = {g in Aut(K) (no transpose): alpha fixes A and B} -- such g fix every cube literal (beta fixes the big-cell
columns of rows A,B because the entries 4/3 there are unique in the row), so the cube's solution set is H-invariant
and the lex-leader under H (multiplier u = 1 only) keeps at least one solution per H-orbit inside the cube. [proved]
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'o19fullSAT')); sys.path.insert(0, os.path.join(HERE, '..', 'o19Ksat'))
from gen2 import build, autK, var_order, image


def stab_AB(K, rA, rB):
    G = autK(K, with_transpose=False)
    m = len(K)
    ident = (0, tuple(range(m)), tuple(range(m)))
    rows = [r for r in (rA, rB) if r is not None]
    bigc = [j for r in rows for j in range(m) if K[r][j] >= 2]
    # keep g only if it fixes every cube literal: rows A,B and every big-cell column of A,B
    return [g for g in G if all(g[1][r] == r for r in rows) and all(g[2][j] == j for j in bigc) and g != ident]


def build_cube(K, p, rA, skA, rB, skB, H=None, lexlen=400):
    F, P, info = build(K, p, False, 0)
    for row, sk in ((rA, skA), (rB, skB)):
        if sk is None:
            continue
        for j, xs in sk:
            for x in range(1, p):
                F.add([P[x, row, j]] if x in xs else [-P[x, row, j]])
    if H:
        order = var_order(K, p)
        for g in H:
            e_prev = None; cnt = 0
            for key in order:
                v = P[key]; w = P[image(g, 1, p, key)]
                if v == w:
                    continue
                F.add([-v, w] if e_prev is None else [-e_prev, -v, w])
                cnt += 1
                if cnt >= lexlen:
                    break
                e = F.new(); pre = [] if e_prev is None else [-e_prev]
                F.add(pre + [v, w, e]); F.add(pre + [-v, -w, e]); e_prev = e
    return F, P
