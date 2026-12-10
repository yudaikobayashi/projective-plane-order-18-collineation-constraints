"""independent recount of the (12,13) pairings: branch over differences d (not over x), recompute R12/R13 from K's
cell sizes directly.  usage: xpair2.py N (first N kept cubes + panel) -> compares with r2pair_*.txt counts"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from run import read_Ks, KF, skeletons
p = 19; K = read_Ks(KF)[0]
LA = skeletons(K[12], p, True); LB = skeletons(K[13], p, False)
def cnt(skA, skB):
    big12 = {j: set(xs) for j, xs in skA}; big13 = {j: set(xs) for j, xs in skB}
    one12 = [j for j in range(17) if K[12][j] == 1]; one13 = [j for j in range(17) if K[13][j] == 1]
    U12 = set(range(1, p)) - set().union(*big12.values()); U13 = set(range(1, p)) - set().union(*big13.values())
    # columns where row12 big & row13 one, and vice versa
    c1 = [j for j in big12 if j in one13]; c2 = [j for j in big13 if j in one12]
    assert len(c1) == 1 and len(c2) == 1
    tot = 0
    for u in U13:                       # row-13 label in column c1
        if u in big12[c1[0]]: continue
        for v in U12:                   # row-12 label in column c2
            if v in big13[c2[0]]: continue
            D = [(u - x) % p for x in big12[c1[0]]] + [(y - v) % p for y in big13[c2[0]]]
            if len(set(D)) < 8: continue
            need = sorted(set(range(1, p)) - set(D))
            A = U12 - {v}; B = U13 - {u}
            def rec(t, A, B):
                if t == len(need): return 1
                d = need[t]; s = 0
                for x in A:
                    y = (x + d) % p
                    if y in B: s += rec(t + 1, A - {x}, B - {y})
                return s
            tot += rec(0, frozenset(A), frozenset(B))
    return tot
ref = {}
for f in os.listdir(HERE):
    if f.startswith('r2pair_') and f.endswith('.txt'):
        for l in open(os.path.join(HERE, f)):
            c, n = l.split(); ref[c] = int(n)
keys = list(ref)[:int(sys.argv[1])] + open(os.path.join(HERE, 'panel29.txt')).read().strip().split(',')
bad = 0
for c in keys:
    i, k = map(int, c.split(':'))
    n = cnt(LA[i], LB[k])
    if c in ref and ref[c] != n: bad += 1; print('MISMATCH', c, n, ref[c])
print('checked', len(keys), 'mismatch', bad)
