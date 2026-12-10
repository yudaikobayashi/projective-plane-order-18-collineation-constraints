"""Independent check of gg.c's outer list (orbits of multipliers x in-group permutations) on a [3,3,3] row whose
3-cells sit in a 2-column group and a 1-column group.  Python, no shared code."""
import itertools
p = 19; X = range(1, p)
def diffs(c): return [((a - b) % p) for a in c for b in c if a != b]
cells = [frozenset(c) for c in itertools.combinations(X, 3) if len(set(diffs(c))) == 6]
lab = set()
for c0 in cells:
    d0 = set(diffs(c0))
    for c1 in cells:
        if c1 & c0 or set(diffs(c1)) & d0: continue
        d1 = d0 | set(diffs(c1))
        for c2 in cells:
            if c2 & (c0 | c1) or set(diffs(c2)) & d1: continue
            lab.add((c0, c1, c2))
print('labelled', len(lab))
def key(t):   # group {0,1} unordered, cell 2 alone
    a, b, c = (tuple(sorted(x)) for x in t)
    return (tuple(sorted([a, b])), c)
canon = set()
for t in lab:
    canon.add(min(key(tuple(frozenset(x * u % p for x in cc) for cc in t)) for u in X))
print('orbits', len(canon))
