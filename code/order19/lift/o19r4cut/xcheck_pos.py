"""compare per-cube histograms of 'feasible 4-column pairs per pairing' (capped at 3): Python tri vs C tri_v."""
import sys, os, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import tri
from run import pairings
C = collections.defaultdict(collections.Counter)
for l in open('pos400.txt'):
    _, c, q, g = l.split(); C[c][min(int(g), 3)] += 1
cubes = [l.split()[0] for l in open('cubes_sets.txt')][:400]
bad = 0; posunits = []
for c in cubes[:int(sys.argv[1])]:
    i, k = map(int, c.split(':')); prs = pairings(tri.LA[i], tri.LB[k])
    A4 = frozenset(dict(tri.LA[i])[4]); B4 = frozenset(dict(tri.LB[k])[5]); h = collections.Counter()
    for t, pr in enumerate(prs):
        s4 = set(); tri.count3_raw(A4, B4, pr, False, s4)
        if s4: h[len(s4)] += 1; posunits += [(c, t, pr[2].index(q)) for q in s4]
    if h != C[c]: bad += 1; print('MISMATCH', c, dict(h), dict(C[c]))
print('cubes', min(len(cubes), int(sys.argv[1])), 'mismatch', bad, 'positive units', len(posunits))
open('posunits.txt', 'w').write('\n'.join(f'{c} {t} {u}' for c, t, u in posunits))
