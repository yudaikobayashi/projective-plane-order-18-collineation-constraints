"""Independent check: which classes contain the 4-row sub-configurations Q and S4 (rows of K or K^T).
usage: python -I contain.py KFILE [KFILE...]"""
import sys, itertools, json
Q = [(3,0,3,0),(3,0,1,4)] + [(2,2,0,0)]*3 + [(1,1,1,1)]*6 + [(0,3,4,1),(0,3,0,3)] + [(0,0,1,1)]*4
S4 = [(3,2,2,3)] + [(3,1,1,0)]*2 + [(1,2,0,1)] + [(1,1,1,1)]*2 + [(1,1,0,1)]*2 + [(1,0,2,1)] + [(1,0,1,1)]*2 + \
     [(1,0,0,1),(0,4,0,0),(0,2,4,0)] + [(0,1,1,3)]*2 + [(0,0,2,0)]
for name, C in (('Q', Q), ('S4', S4)):
    assert len(C) == 17 and all(sum(c[i] for c in C) == 18 for i in range(4)), name
def rtype(row):
    return tuple(sorted((v for v in row if v >= 2), reverse=True))
def has(M, C):
    types = [tuple(sorted((c[i] for c in C if c[i] >= 2), reverse=True)) for i in range(4)]
    target = sorted(C)
    cand = [[a for a in range(17) if rtype(M[a]) == t] for t in types]
    for rows in itertools.product(*cand):
        if len(set(rows)) < 4: continue
        cols = sorted(tuple(M[r][j] for r in rows) for j in range(17))
        if cols == target: return rows
    return None
for fn in sys.argv[1:]:
    hits = {'Q': [], 'S4': []}
    for idx, line in enumerate(open(fn)):
        line = line.strip()
        if not line or line.startswith('#'): continue
        line = line.split()[-1]
        rows = [[int(ch) for ch in r] for r in line.split(",")]
        assert len(rows) == 17 and all(len(r) == 17 for r in rows)
        T = [list(c) for c in zip(*rows)]
        for name, C in (('Q', Q), ('S4', S4)):
            for side, M in (('K', rows), ('KT', T)):
                r = has(M, C)
                if r is not None:
                    hits[name].append((idx, side, r)); break
    print(fn)
    for name in hits:
        print(' ', name, len(hits[name]), [h[0] for h in hits[name]])
        for h in hits[name][:40]: print('    ', h)
