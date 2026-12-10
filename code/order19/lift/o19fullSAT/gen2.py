"""o19fullSAT encoding A: whole 0/1 lift of an orbit matrix K (p = n+1 prime, m = p-2 orbits) as one CNF.

Model (same as o19Ksat/gen.py, free19): pi_x (x in Z_p^*) bijections lines->point orbits,
P[x,a,j] = [pi_x(j) = a] = [x in S_aj], sum_x P_x = K, and for every d != 0 the set
T_d = {pi_{x+d} pi_x^{-1}} is sharply transitive (Latin), dual T'_d optional.

New here:
  * symmetry breaking by lex-leader over G = (Aut(K) incl. transpose-duality) x Z_p^* (multipliers);
    every non-identity element of G (or a random sample if G is large) gets a truncated lex-leader constraint.
    transpose element: S'_{ja} = -S_{aj} (dual plane, derived in NOTES.md 1).
  * optional cube prefix (list of literals) and planted partial solutions for calibration.
  * helper apply_g used by the tests to check that G maps solutions to solutions.

usage: python gen2.py KFILE IDX OUT.cnf [--p 19] [--dual] [--sb N] [--lexlen L]
"""
import sys, os, itertools, argparse, json, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'o19Ksat'))
from gen import CNF  # sequential counter, eo/amo


def read_Ks(fn):
    """Each line: digit strings of equal length L, exactly L of them (an optional index prefix is skipped)."""
    import re
    out = []
    for line in open(fn):
        toks = re.findall(r'[0-9]+', line)
        for L in sorted({len(t) for t in toks}, reverse=True):
            rows = [t for t in toks if len(t) == L]
            if len(rows) == L and L >= 3:
                out.append([[int(c) for c in r] for r in rows])
                break
    return out


def autK(K, with_transpose=True, limit=100000):
    """All (t, alpha, beta) with K'[alpha a][beta j] = K[a][j], K' = K (t=0) or K^T (t=1).
    Meaning on solutions: t=0: S'_{alpha a, beta j} = S_{aj};  t=1: S'_{beta j, alpha a} = -S_{aj}."""
    m = len(K)
    res = []
    KT = [list(r) for r in zip(*K)]
    for t in ([0, 1] if with_transpose else [0]):
        # need perms alpha (rows of K -> rows of K2) and beta with K2[alpha a][beta j] = K[a][j], K2 = K for t=0.
        # for t=1: S'_{beta j, alpha a}: K'[beta j][alpha a] = K[a][j]  <=>  K^T[alpha a][beta j] = K[a][j] with K' = K
        K2 = K if t == 0 else KT
        rs = lambda M, i: tuple(sorted(M[i]))
        cs = lambda M, j: tuple(sorted(M[i][j] for i in range(m)))
        alpha = [-1] * m
        used = [False] * m

        def rec_rows(a):
            if len(res) >= limit:
                return
            if a == m:
                # columns: bipartite match columns j -> beta j with K2[alpha i][beta j] = K[i][j] for all i
                colsig = {}
                for j2 in range(m):
                    colsig.setdefault(tuple(K2[alpha[i]][j2] for i in range(m)), []).append(j2)
                need = [tuple(K[i][j] for i in range(m)) for j in range(m)]
                groups = {}
                for j in range(m):
                    groups.setdefault(need[j], []).append(j)
                opts = []
                for sig, js in groups.items():
                    tgt = colsig.get(sig, [])
                    if len(tgt) != len(js):
                        return
                    opts.append((js, tgt))
                # all bijections within groups
                def rec_c(k, beta):
                    if len(res) >= limit:
                        return
                    if k == len(opts):
                        res.append((t, tuple(alpha), tuple(beta)))
                        return
                    js, tgt = opts[k]
                    for perm in itertools.permutations(tgt):
                        b2 = list(beta)
                        for j, j2 in zip(js, perm):
                            b2[j] = j2
                        rec_c(k + 1, b2)
                rec_c(0, [-1] * m)
                return
            for a2 in range(m):
                if not used[a2] and rs(K2, a2) == rs(K, a):
                    # partial consistency: column multisets restricted to chosen rows
                    alpha[a] = a2
                    ok = True
                    A = [alpha[i] for i in range(a + 1)]
                    left = sorted(tuple(K[i][j] for i in range(a + 1)) for j in range(m))
                    right = sorted(tuple(K2[A[i]][j] for i in range(a + 1)) for j in range(m))
                    if left != right:
                        ok = False
                    if ok:
                        used[a2] = True
                        rec_rows(a + 1)
                        used[a2] = False
                    alpha[a] = -1
        rec_rows(0)
    return res


def var_order(K, p):
    m = len(K)
    cells = sorted(((K[a][j], a, j) for a in range(m) for j in range(m) if K[a][j]), key=lambda c: (-c[0], c[1], c[2]))
    return [(x, a, j) for (_, a, j) in cells for x in range(1, p)]


def image(g, u, p, key):
    """image of variable (x,a,j) under (t,alpha,beta) then multiplier u."""
    t, al, be = g
    x, a, j = key
    if t == 0:
        return ((u * x) % p, al[a], be[j])
    return ((-u * x) % p, be[j], al[a])


def build(K, p, dual=False, nsb=0, lexlen=400, seed=1, cube=None, plant=None, nfix=0, transpose_sb=True):
    m = len(K)
    assert m == p - 2
    X = list(range(1, p))
    F = CNF()
    P = {}
    for x in X:
        for a in range(m):
            for j in range(m):
                if K[a][j]:
                    P[x, a, j] = F.new()
    for x in X:
        for a in range(m):
            F.eo([P[x, a, j] for j in range(m) if K[a][j]])
        for j in range(m):
            F.eo([P[x, a, j] for a in range(m) if K[a][j]])
    for a in range(m):
        for j in range(m):
            if K[a][j]:
                F.exactly([P[x, a, j] for x in X], K[a][j])
    cols = [set(j for j in range(m) if K[a][j]) for a in range(m)]
    rows = [set(a for a in range(m) if K[a][j]) for j in range(m)]

    def latin(sets, getP):
        for d in range(1, (p - 1) // 2 + 1):
            xs = [x for x in X if (x + d) % p != 0]
            Q = {}
            for x in xs:
                y = (x + d) % p
                for a in range(m):
                    for b in range(m):
                        q = Q[x, a, b] = F.new()
                        com = sets[a] & sets[b]
                        for j in com:
                            F.add([-getP(x, a, j), -getP(y, b, j), q])
                            F.add([-q, -getP(x, a, j), getP(y, b, j)])
                            F.add([-q, -getP(y, b, j), getP(x, a, j)])
                        if not com:
                            F.add([-q])
                for a in range(m):
                    F.eo([Q[x, a, b] for b in range(m)])
                for b in range(m):
                    F.eo([Q[x, a, b] for a in range(m)])
            for a in range(m):
                for b in range(m):
                    F.eo([Q[x, a, b] for x in xs])
    latin(cols, lambda x, a, j: P[x, a, j])
    if dual:
        latin(rows, lambda x, j, a: P[x, a, j])
    info = {}
    if nsb:
        G = autK(K, with_transpose=transpose_sb)
        info['autK'] = len(G)
        info['autK_t1'] = sum(1 for g in G if g[0] == 1)
        ident = (0, tuple(range(m)), tuple(range(m)))
        els = [(g, u) for g in G for u in X if not (g == ident and u == 1)]
        info['G'] = len(els) + 1
        rnd = random.Random(seed)
        if len(els) > nsb:
            els = rnd.sample(els, nsb)
        order = var_order(K, p)
        nlex = 0
        for g, u in els:
            e_prev = None
            cnt = 0
            for key in order:
                v = P[key]
                w = P[image(g, u, p, key)]
                if v == w:
                    continue
                # prefix equal (e_prev or start) -> v <= w   [solution vector is lex-min: 1 > 0 so v=1,w=0 forbidden]
                if e_prev is None:
                    F.add([-v, w])
                else:
                    F.add([-e_prev, -v, w])
                cnt += 1
                if cnt >= lexlen:
                    break
                e = F.new()
                pre = [] if e_prev is None else [-e_prev]
                F.add(pre + [v, w, e])
                F.add(pre + [-v, -w, e])
                e_prev = e
            nlex += 1
        info['lex'] = nlex
    if cube:
        for lit in cube:
            F.add([lit])
    if plant is not None:
        for (x, a, j), v in P.items():
            if x <= nfix:
                F.add([v] if x in plant[a][j] else [-v])
    info['vars'] = F.n
    info['clauses'] = len(F.cl)
    return F, P, info


def decode(P, model_set, K, p):
    m = len(K)
    pi = {x: [None] * m for x in range(1, p)}
    for (x, a, j), v in P.items():
        if v in model_set:
            pi[x][j] = a
    return pi


def check(K, p, pi):
    """independent of the encoding: bijections, sum = K, every T_d sharply transitive (all d, both directions)."""
    m = len(K)
    X = range(1, p)
    for x in X:
        if sorted(pi[x]) != list(range(m)):
            return 'not a bijection'
    S = [[0] * m for _ in range(m)]
    for x in X:
        for j in range(m):
            S[pi[x][j]][j] += 1
    if S != K:
        return 'sum != K'
    for d in range(1, p):
        seen = set()
        for x in X:
            y = (x + d) % p
            if y == 0:
                continue
            for j in range(m):
                e = (pi[x][j], pi[y][j])
                if e in seen:
                    return f'T_{d} not sharp'
                seen.add(e)
        if len(seen) != m * m:
            return f'T_{d} count'
    return 'ok'


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('kfile'); ap.add_argument('idx', type=int); ap.add_argument('out')
    ap.add_argument('--p', type=int, default=19)
    ap.add_argument('--dual', action='store_true')
    ap.add_argument('--sb', type=int, default=0)
    ap.add_argument('--lexlen', type=int, default=400)
    a = ap.parse_args()
    K = read_Ks(a.kfile)[a.idx]
    F, P, info = build(K, a.p, a.dual, a.sb, a.lexlen)
    F.write(a.out)
    print(json.dumps(info))
