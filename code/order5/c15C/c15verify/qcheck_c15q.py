# c15Q stage 4: the 44 PSD survivors (c15Q/final2.json); the 34 non-alive ones must violate Prop. o5Q on some side.
# also compares eps_p(A) with the first program's (Q) failure primes on every side. -> q_c15q.json
import sys, json, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, ".."); import _prio; _prio.below_normal()
import vlib, qcheck as q
from math import isqrt
d = json.load(open('../c15Q/final2.json')); out = []; agree = 0; tot = 0
for o in d:
    B = np.load('../c15Q/' + o['file'].replace(chr(92), '/'))[o['idx']]
    r = {'file': o['file'], 'idx': o['idx'], 'alive_first': o['alive']}
    for s in 'td':
        A = vlib.A_of(B, s); dd = q.leading_minors(A)
        if dd is None or dd[-1] == 0: r[s] = 'singular/not PD'; continue
        D = q.diag_of(dd); det = dd[-1]
        ps = sorted(p for p in q.small_primes_of(D) if p > 2)
        fail = [p for p in ps if q.eps(D, p) == -1]
        r[s] = {'det13sq': isqrt(13 * det) ** 2 == 13 * det, 'eps_fail': fail}
        tot += 1; agree += (fail == sorted(o[s]['Q_fail']))
    r['excluded_by_Q'] = any(isinstance(r[s], dict) and (r[s]['eps_fail'] or not r[s]['det13sq']) for s in 'td')
    out.append(r)
json.dump(out, open('q_c15q.json', 'w'), indent=1)
print('sides compared', tot, 'same failing primes', agree)
print('non-alive excluded by (Q):', sum(r['excluded_by_Q'] for r in out if not r['alive_first']), 'of', sum(not r['alive_first'] for r in out))
print('alive excluded by (Q):', sum(r['excluded_by_Q'] for r in out if r['alive_first']))
