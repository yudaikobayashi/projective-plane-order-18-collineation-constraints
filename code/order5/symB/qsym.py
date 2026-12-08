r"""Proposition o5Q (Hasse invariants) and v_3(det A) on the classes of Theorem o5symB (data/C_Z9.json, data/C_Z3^2.json).
For each class and side (t: A = 18I+5J-B^T B, d: A = 18I+5J-B B^T): det A in 13 (Q^x)^2, the odd primes p with
eps_p(A) = -1, v_3(det A), and the stage at which Proposition o5crit fails (stored criterion data).
usage: python qsym.py   (from this folder; requires numpy, sympy; about a minute)"""
import sys, os, json
from collections import Counter
import numpy as np, sympy
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'criterion', 'hasse'))
from qv import ldl_diag, sqint, hasse

def v3(x):
    v = 0
    while x % 3 == 0: x //= 3; v += 1
    return v

res = {}
for fam in ['Z9', 'Z3^2']:
    out = []
    for c in json.load(open(os.path.join(here, 'data', f'C_{fam}.json'))):
        B = np.array(c['B'], dtype=np.int64)
        sides = {}
        for side, M in (('t', B), ('d', B.T)):
            A = 18*np.eye(27, dtype=np.int64) + 5 - M.T @ M
            det = int(sympy.Matrix(A.tolist()).det())
            detok = sympy.sqrt(13*det).is_integer
            dA = [sqint(x) for x in ldl_diag(A)]
            bad = [p for p in sorted(sympy.factorint(det)) if p != 2 and hasse(dA, p) == -1]
            cr = c['crit_' + side]
            stage = '9-sets<39' if cr['cands'] < 39 else ('partitions<13' if cr['parts'] < 13 else 'compatibility')
            sides[side] = dict(det_ok=bool(detok), bad=bad, v3=v3(det), stage=stage, maxclique=cr['maxclique'])
        out.append(dict(k=c['k'], **sides))
    res[fam] = out
    Qok = [x for x in out if all(x[s]['det_ok'] and not x[s]['bad'] for s in 'td')]
    print(f'{fam}: {len(out)} classes; excluded by Proposition o5Q (some side): {len(out) - len(Qok)}; pass on both sides: {len(Qok)}')
    print('  failing primes:', dict(Counter(tuple(x[s]['bad']) for x in out for s in 'td')))
    print('  passing classes: stages', dict(Counter((x['t']['stage'], x['d']['stage']) for x in Qok)),
          ' max clique (larger side)', dict(Counter(max(x['t']['maxclique'], x['d']['maxclique']) for x in Qok)))
    print('  v_3(det A):', dict(Counter(x[s]['v3'] for x in out for s in 'td')))
json.dump(res, open(os.path.join(here, 'data', 'qsym.json'), 'w'))
