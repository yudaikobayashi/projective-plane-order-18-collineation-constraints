"""plan for the r_K = 5 classes: best pair (A,B) (in K or K^T, transpose symmetry [proved, o19fullSAT sec 0]),
cube count, and the third-row order (rows with no big cell in a group column first).  writes r5/plan.json"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
def typ(r): return tuple(sorted([v for v in r if v > 1], reverse=True))
can = {(4, 3): 56, (3, 3, 3): 4912, (4, 2, 2, 2): 92016}; al = {(4, 3): 1008, (3, 3, 3): 88320, (4, 2, 2, 2): 1656288}
plan = []
for idx, l in enumerate(open(os.path.join(HERE, '..', 'o19rK5', 'K_r5_open.txt'))):
    K = [list(map(int, r)) for r in l.split()[-1].split(',')]
    best = None
    for side, M in (('R', K), ('C', [list(x) for x in zip(*K)])):
        for a in range(17):
            for b in range(17):
                if a == b: continue
                ta, tb = typ(M[a]), typ(M[b])
                if ta not in can or tb not in al: continue
                n = can[ta] * al[tb]; sh = sum(1 for c in range(17) if M[a][c] == 1 and M[b][c] == 1)
                if best is None or (n, -sh) < best[0]: best = ((n, -sh), side, a, b, M)
    if best is None: plan.append(dict(idx=idx, cubes=None)); continue
    (n, _), side, a, b, M = best
    grp = [c for c in range(17) if (M[a][c], M[b][c]) in ((1, 1), (1, 0), (0, 1))]
    empty = [c for c in range(17) if M[a][c] == 0 and M[b][c] == 0]
    info = []
    for r in range(17):
        if r in (a, b): continue
        gb = sum(1 for c in grp if M[r][c] >= 2); fb = sum(1 for c in range(17) if M[r][c] >= 2 and c not in grp and c not in empty)
        info.append((gb, -fb, r))
    info.sort()
    plan.append(dict(idx=idx, side=side, A=a, B=b, cubes=n, sh=-best[0][1], rows=[r for _, _, r in info], gbig=[g for g, _, _ in info],
                     K=','.join(''.join(map(str, row)) for row in M)))
json.dump(plan, open(os.path.join(HERE, 'r5', 'plan.json'), 'w'), indent=0)
for p in plan:
    if p['cubes'] and p['cubes'] < 1e8: print(p['idx'], p['side'], p['A'], p['B'], p['cubes'], p['sh'], p['rows'][:6], p['gbig'][:6])
