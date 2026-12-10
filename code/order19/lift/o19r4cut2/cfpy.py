"""Second implementation (Python, independent of cf.c) of the column-free star filter, NOTES sec 1-2.
Different algorithms from cf.c:
  - pairings: branch on the A-labels in increasing order (cf.c branches on the smallest missing difference);
  - third row existence: column-by-column set enumeration of the cells of row r (itertools.combinations),
    then the 1-cells of the shared (SH) group by a label-matching DFS, then the empty-column big cells by brute force
    (cf.c uses exact-cover branching on the uncovered R2 differences).
Only the group structure SH (A = B = 1) is supported here (no AF/BF columns), which covers r4#2, r4#3 and the
standard [4,3] pairs.  usage: python -I cfpy.py KIDX A B iA:iB[,iA:iB...] ROWS  -> per pairing: canonical key + exists per row
"""
import sys, itertools
p = 19; Z = frozenset(range(1, p)); M = 17


def readK(path, idx):
    line = open(path).read().split('\n')[idx]
    return [list(map(int, r)) for r in line.split()[1].split(',')]


def getK(spec):
    """spec = 'i' (o19rK/K_r4_all.txt line i) or 'r5:i' (r5/plan.json entry i, K possibly transposed) -> (K, Kstr)"""
    import os, json
    here = os.path.dirname(os.path.abspath(__file__))
    if str(spec).startswith('r5:'):
        Kstr = json.load(open(os.path.join(here, 'r5', 'plan.json')))[int(spec[3:])]['K']
    else:
        Kstr = open(os.path.join(here, '..', 'o19rK', 'K_r4_all.txt')).read().split('\n')[int(spec)].split()[1]
    return [list(map(int, r)) for r in Kstr.split(',')], Kstr


def skeletons(row, canonical):
    cells = [(j, k) for j, k in enumerate(row) if k >= 2]
    out = []
    def rec(ci, used, R1, cur):
        if ci == len(cells):
            if R1 == Z: out.append(tuple(cur))
            return
        j, k = cells[ci]
        for T in itertools.combinations(sorted(Z - used), k):
            d = [(a - b) % p for a in T for b in T if a != b]
            if len(set(d)) != len(d) or set(d) & R1: continue
            rec(ci + 1, used | set(T), R1 | set(d), cur + [frozenset(T)])
    rec(0, frozenset(), frozenset(), [])
    if canonical:
        def key(sk): return tuple(sum(1 << x for x in T) for T in sk)
        res = []
        for sk in out:
            k0 = key(sk)
            if all(key([frozenset(x * u % p for x in T) for T in sk]) >= k0 for u in range(2, p)): res.append(sk)
        out = res
    return [dict(zip([j for j, _ in cells], sk)) for sk in out]


class Ctx:
    def __init__(self, K, A, B):
        self.K, self.A, self.B = K, A, B
        self.SH = [j for j in range(M) if K[A][j] == 1 and K[B][j] == 1]
        assert not [j for j in range(M) if (K[A][j] == 1) != (K[B][j] == 1) and min(K[A][j], K[B][j]) == 0 and max(K[A][j], K[B][j]) == 1], 'AF/BF not supported'
        self.specA = [j for j in range(M) if K[A][j] == 1 and K[B][j] >= 2]
        self.specB = [j for j in range(M) if K[A][j] >= 2 and K[B][j] == 1]

    def pairings(self, skA, skB):
        K, A, B = self.K, self.A, self.B
        fixed = []
        for j in range(M):
            if K[A][j] >= 2 and K[B][j] >= 2:
                if skA[j] & skB[j]: return []
                fixed += [(b - a) % p for a in skA[j] for b in skB[j]]
        if len(set(fixed)) != len(fixed): return []
        RA = Z - set().union(*skA.values()); RB = Z - set().union(*skB.values())
        out = []
        # specific labels: A's 1-cells in B-big columns, B's 1-cells in A-big columns
        def spec(iA, iB, D, ra, rb, xs, ys):
            if iA < len(self.specA):
                j = self.specA[iA]
                for x in sorted(ra):
                    if x in skB[j]: continue
                    nd = [(b - x) % p for b in skB[j]]
                    if set(nd) & D: continue
                    spec(iA + 1, iB, D | set(nd), ra - {x}, rb, xs + [(j, x)], ys)
                return
            if iB < len(self.specB):
                j = self.specB[iB]
                for y in sorted(rb):
                    if y in skA[j]: continue
                    nd = [(y - a) % p for a in skA[j]]
                    if set(nd) & D: continue
                    spec(iA, iB + 1, D | set(nd), ra, rb - {y}, xs, ys + [(j, y)])
                return
            xl = sorted(ra)
            def rec(t, used, D2, cur):
                if t == len(xl):
                    out.append((tuple(xs), tuple(ys), tuple(sorted(cur)))); return
                x = xl[t]
                for y in rb - used:
                    d = (y - x) % p
                    if d and d not in D2: rec(t + 1, used | {y}, D2 | {d}, cur + [(x, y)])
            if len(ra) == len(self.SH): rec(0, frozenset(), D, [])
        spec(0, 0, frozenset(fixed), frozenset(RA), frozenset(RB), [], [])
        return out

    def exists(self, skA, skB, pr, r):
        """row r completable with R1(r), R2(A,r), R2(B,r) exact, disjointness; SH pairs to SH columns column-free."""
        K, A, B = self.K, self.A, self.B; self.witness = []
        xs, ys, pairs = pr
        SA = {j: set(skA.get(j, ())) for j in range(M)}; SB = {j: set(skB.get(j, ())) for j in range(M)}
        for j, x in xs: SA[j] = {x}
        for j, y in ys: SB[j] = {y}
        for j in self.SH: SA[j] = SB[j] = None
        row = K[r]
        fixedcells = [j for j in range(M) if row[j] >= 1 and j not in self.SH and (SA[j] or SB[j])]
        emptybig = [row[j] for j in range(M) if row[j] >= 2 and not SA[j] and not SB[j] and j not in self.SH]
        shbig = [j for j in self.SH if row[j] >= 2]
        n1 = sum(1 for j in self.SH if row[j] == 1)

        def diffs(T, S): return [(t - s) % p for t in T for s in S]

        def empty_fill(used, R1):
            ks = sorted(emptybig, reverse=True)
            def rec(i, used, R1):
                if i == len(ks): return R1 == Z
                for T in itertools.combinations(sorted(Z - used), ks[i]):
                    d = [(a - b) % p for a in T for b in T if a != b]
                    if len(set(d)) != len(d) or set(d) & R1: continue
                    if rec(i + 1, used | set(T), R1 | set(d)): return True
                return False
            return rec(0, used, R1)

        def ones(used, R1, L1, L2, freepairs):
            # choose n1 of the free pairs and a label each, all differences fresh; then L1 = L2 = Z required
            fp = sorted(freepairs)
            def rec(i, k, used, L1, L2):
                if k == n1:
                    return L1 == Z and L2 == Z and empty_fill(used, R1)
                if len(fp) - i < n1 - k: return False
                x, y = fp[i]
                for t in sorted(Z - used - {x, y}):
                    a, b = (t - x) % p, (t - y) % p
                    if a in L1 or b in L2: continue
                    if rec(i + 1, k + 1, used | {t}, L1 | {a}, L2 | {b}):
                        self.witness.append(('one', (x, y), t)); return True
                return rec(i + 1, k, used, L1, L2)
            return rec(0, 0, used, L1, L2)

        cells = [('f', j) for j in fixedcells] + [('s', j) for j in shbig]
        def rec(ci, used, R1, L1, L2, freepairs):
            if ci == len(cells):
                return ones(used, R1, L1, L2, freepairs)
            kind, j = cells[ci]; k = row[j]
            opts = [(SA[j] or set(), SB[j] or set(), None)] if kind == 'f' else [({x}, {y}, (x, y)) for (x, y) in freepairs]
            for sa, sb, pq in opts:
                for T in itertools.combinations(sorted(Z - used - sa - sb), k):
                    d = [(a - b) % p for a in T for b in T if a != b]
                    if len(set(d)) != len(d) or set(d) & R1: continue
                    e1 = diffs(T, sa); e2 = diffs(T, sb)
                    if len(set(e1)) != len(e1) or set(e1) & L1 or len(set(e2)) != len(e2) or set(e2) & L2: continue
                    if rec(ci + 1, used | set(T), R1 | set(d), L1 | set(e1), L2 | set(e2), freepairs - {pq} if pq else freepairs):
                        self.witness.append(('cell', j, pq, T))
                        return True
            return False
        return rec(0, frozenset(), frozenset(), frozenset(), frozenset(), frozenset(pairs))


if __name__ == '__main__':
    import os, time
    HERE = os.path.dirname(os.path.abspath(__file__))
    K = readK(os.path.join(HERE, '..', 'o19rK', 'K_r4_all.txt'), int(sys.argv[1]))
    A, B = int(sys.argv[2]), int(sys.argv[3]); C = Ctx(K, A, B)
    LA = skeletons(K[A], True); LB = skeletons(K[B], False)
    rows = [int(x) for x in sys.argv[5].split(',')]
    for c in sys.argv[4].split(','):
        iA, iB = map(int, c.split(':')); t0 = time.time()
        prs = C.pairings(LA[iA], LB[iB])
        for pr in prs:
            ex = [int(C.exists(LA[iA], LB[iB], pr, r)) for r in rows]
            print(c, 'spec', ' '.join(f'c{j}={x}' for j, x in pr[0] + pr[1]), 'pairs', ' '.join(f'{x},{y}' for x, y in pr[2]), 'exists', ' '.join(f'r{r}={e}' for r, e in zip(rows, ex)), flush=True)
        print(c, 'npairings', len(prs), 'time', round(time.time() - t0, 1), flush=True)
