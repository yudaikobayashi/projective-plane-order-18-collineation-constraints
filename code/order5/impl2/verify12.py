"""Decode a cadical model for enc12.py (x vars are 1..112, x[E][L] = 7E+L+1) and check every condition directly.
usage: python -I verify12.py model.txt [profilefile]   (prints the actual profiles, writes them with -w file)"""
import sys, itertools, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ftypes import profiles
NW, NL = 16, 7
vals = set()
for l in open(sys.argv[1]):
    if l.startswith('v'):
        vals.update(int(t) for t in l.split()[1:])
W = [[1 if (7 * E + L + 1) in vals else 0 for L in range(NL)] for E in range(NW)]
for w in W: print(''.join(map(str, w)))
bal = all(sum(W[E][L] for E in range(NW)) == 8 for L in range(NL))
ag = {(E, E2): sum(W[E][L] == W[E2][L] for L in range(NL)) for E in range(NW) for E2 in range(NW) if E != E2}
amax = max(ag.values())
prof = [tuple(sum(1 for E2 in range(NW) if E2 != E and ag[E, E2] == k) for k in range(6)) for E in range(NW)]
OK = profiles(NW - 1, True)
Nmax = max(sum(1 for E in range(NW) if W[E][L] == y and W[E][L2] == y2)
           for L, L2 in itertools.combinations(range(NL), 2) for y in (0, 1) for y2 in (0, 1))
rowlex = all(W[E] < W[E + 1] for E in range(NW - 1))
cols = [[W[E][L] for E in range(NW)] for L in range(NL)]
collex = all(cols[L] < cols[L + 1] for L in range(NL - 1))
print('balanced', bal, '| max a', amax, '| profiles in 32 types', sum(p in OK for p in prof), '/', NW,
      '| max pair cell', Nmax, '| row0 zero', not any(W[0]), '| rowlex', rowlex, '| collex', collex)
if '-w' in sys.argv:
    open(sys.argv[sys.argv.index('-w') + 1], 'w').write('\n'.join(' '.join(map(str, p)) for p in sorted(set(prof))) + '\n')
