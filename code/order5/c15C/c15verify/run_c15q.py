# the 10 stage-4 survivors of c15Q (c15Q/final2.json, alive): regular -> crit_regular, singular -> crit_singular. -> c15q.json
import sys, json, time, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, ".."); import _prio; _prio.below_normal()
import vlib
d = json.load(open('../c15Q/final2.json')); out = []
for o in d:
    if not o['alive']: continue
    f = '../c15Q/' + o['file'].replace(chr(92), '/'); B = np.load(f)[o['idx']]
    r = {'file': o['file'], 'idx': o['idx']}
    for s in 'td':
        A = vlib.A_of(B, s); t0 = time.time()
        adj, det = vlib.adj_det(A)
        if det != 0:
            x = vlib.crit_regular(A); x.pop('clique')
        else:
            x = vlib.crit_singular(A)
        x['sec'] = round(time.time() - t0, 2); r[s] = x
    print(json.dumps(r), flush=True); out.append(r)
json.dump(out, open('c15q.json', 'w'), indent=1)
