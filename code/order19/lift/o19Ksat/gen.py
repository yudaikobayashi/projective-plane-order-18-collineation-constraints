"""o19Ksat: full 0/1 lift of an orbit matrix K as one CNF.

Model (free19 / e19D): 18 permutations pi_x (x in Z_p^*), P_x[a][j] = [pi_x(j) = a],
K = sum_x P_x, and for every delta != 0 the set T_delta = {pi_{x+delta} pi_x^{-1} : x != 0, -delta}
is sharply transitive on the m = p-2 point orbits.  (Dual: T'_delta = {pi_x^{-1} pi_{x+delta}} also,
implied, added as redundant constraints with --dual.)

Variables
  P[x][a][j]  only for K[a][j] > 0 (cells with K = 0 are absent)
  Q[d][x][a][b] = [pi_{x+d} pi_x^{-1}(a) = b],  d = 1..(p-1)/2  (T_{-d} = T_d^{-1})
  R[d][x][j][k] = [pi_x^{-1} pi_{x+d}(j) = k]   (only with --dual)
Constraints
  each pi_x a bijection (exactly-one per row and per column of P_x, on the support of K)
  cardinality: sum_x P_x[a][j] = K[a][j]  (sequential counter, both directions)
  Q <-> exists j: P_x[a][j] & P_{x+d}[b][j]   (two implications per (a,b,j))
  each Q_{d,x} is a permutation matrix (AMO rows/cols)
  Latin: for each d,(a,b) exactly one x with Q[d][x][a][b]
Symmetry breaking (--sb): multipliers x -> u x (u in Z_p^*) preserve all constraints and K.
  Pick a cell c0 with the largest K; its set S = {x : P_x[c0]} is forced to be the lexicographically
  least set in its multiplier orbit (clauses forbidding every non-least k0-subset).

usage: python gen.py KFILE INDEX OUT.cnf [--p 19] [--dual] [--sb] [--transpose]
"""
import sys, re, itertools, argparse


def read_K(fn, idx):
    Ks = []
    for line in open(fn):
        rows = re.findall(r'[0-9]+', line)
        if len(rows) >= 3 and all(len(r) == len(rows) for r in rows):
            Ks.append([[int(c) for c in r] for r in rows])
    return Ks[idx], len(Ks)


class CNF:
    def __init__(self):
        self.n = 0
        self.cl = []

    def new(self):
        self.n += 1
        return self.n

    def add(self, c):
        self.cl.append(c)

    def amo(self, vs):
        for i in range(len(vs)):
            for k in range(i + 1, len(vs)):
                self.add([-vs[i], -vs[k]])

    def eo(self, vs):
        self.add(list(vs))
        self.amo(vs)

    def exactly(self, vs, k):
        n = len(vs)
        if k == 0:
            for v in vs:
                self.add([-v])
            return
        if k == n:
            for v in vs:
                self.add([v])
            return
        if k == 1:
            self.eo(vs)
            return
        # sequential counter with equivalence: s[i][c] <-> at least c of vs[:i+1], c = 1..k+1
        K1 = k + 1
        prev = None
        for i, v in enumerate(vs):
            cur = [self.new() for _ in range(K1)]
            for c in range(K1):
                # cur[c] (at least c+1) <-> prev[c] or (prev[c-1] and v)  ; prev[-1] := true
                pc = prev[c] if prev else None
                pm = (prev[c - 1] if prev else None) if c > 0 else 'T'
                # ->
                lhs_or = []
                if pc is not None:
                    self.add([-pc, cur[c]])
                    lhs_or.append(pc)
                if pm == 'T':
                    self.add([-v, cur[c]])
                elif pm is not None:
                    self.add([-pm, -v, cur[c]])
                # <- : cur[c] -> pc or v ; cur[c] -> pc or pm
                cl = [-cur[c]] + ([pc] if pc is not None else [])
                self.add(cl + [v])
                if pm != 'T':
                    if pm is None:
                        self.add(cl)
                    else:
                        self.add(cl + [pm])
            prev = cur
        self.add([prev[k - 1]])
        self.add([-prev[k]])

    def write(self, fn):
        with open(fn, 'w') as f:
            f.write(f'p cnf {self.n} {len(self.cl)}\n')
            for c in self.cl:
                f.write(' '.join(map(str, c)) + ' 0\n')


def build(K, p, dual=False, sb=False):
    m = len(K)
    assert m == p - 2 and all(len(r) == m for r in K)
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
    cols = [[j for j in range(m) if K[a][j]] for a in range(m)]
    rows = [[a for a in range(m) if K[a][j]] for j in range(m)]
    for d in range(1, (p - 1) // 2 + 1):
        xs = [x for x in X if (x + d) % p != 0]
        Q = {}
        for x in xs:
            y = (x + d) % p
            for a in range(m):
                for b in range(m):
                    q = Q[x, a, b] = F.new()
                    for j in set(cols[a]) & set(cols[b]):
                        F.add([-P[x, a, j], -P[y, b, j], q])
                        F.add([-q, -P[x, a, j], P[y, b, j]])
                        F.add([-q, -P[y, b, j], P[x, a, j]])
                    if not (set(cols[a]) & set(cols[b])):
                        F.add([-q])
            for a in range(m):
                F.eo([Q[x, a, b] for b in range(m)])
            for b in range(m):
                F.eo([Q[x, a, b] for a in range(m)])
        for a in range(m):
            for b in range(m):
                F.eo([Q[x, a, b] for x in xs])
        if dual:
            R = {}
            for x in xs:
                y = (x + d) % p
                for j in range(m):
                    for k in range(m):
                        r = R[x, j, k] = F.new()
                        com = set(rows[j]) & set(rows[k])
                        for a in com:
                            F.add([-P[x, a, j], -P[y, a, k], r])
                            F.add([-r, -P[x, a, j], P[y, a, k]])
                            F.add([-r, -P[y, a, k], P[x, a, j]])
                        if not com:
                            F.add([-r])
                for j in range(m):
                    F.eo([R[x, j, k] for k in range(m)])
                for k in range(m):
                    F.eo([R[x, j, k] for j in range(m)])
            for j in range(m):
                for k in range(m):
                    F.eo([R[x, j, k] for x in xs])
    info = {}
    if sb:
        k0, a0, j0 = max((K[a][j], a, j) for a in range(m) for j in range(m))
        nforb = 0
        for T in itertools.combinations(X, k0):
            t = tuple(sorted(T))
            orb = min(tuple(sorted((u * z) % p for z in T)) for u in X)
            if orb != t:
                F.add([-P[x, a0, j0] for x in T])
                nforb += 1
        info['sb_cell'] = (a0, j0, k0)
        info['sb_forbidden'] = nforb
    info['vars'] = F.n
    info['clauses'] = len(F.cl)
    return F, P, info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('kfile')
    ap.add_argument('index', type=int)
    ap.add_argument('out')
    ap.add_argument('--p', type=int, default=19)
    ap.add_argument('--dual', action='store_true')
    ap.add_argument('--sb', action='store_true')
    ap.add_argument('--transpose', action='store_true')
    a = ap.parse_args()
    K, nK = read_K(a.kfile, a.index)
    if a.transpose:
        K = [list(r) for r in zip(*K)]
    F, P, info = build(K, a.p, a.dual, a.sb)
    F.write(a.out)
    print(info, flush=True)


if __name__ == '__main__':
    main()
