# final layer-1 filter + class counts
import pickle, sys
import numpy as np
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
sys.path.insert(0, '.')
from l1enum import VAL, P1, form_rank_on_sum0, graph, NM, EM

def m3(G):  # rank_F3 of 9x9 form on 1-perp
    return form_rank_on_sum0(G % 3)

def classes(mats, key):
    reps = []
    for M in mats:
        g = key(M)
        if not any(GraphMatcher(g, h, node_match=NM, edge_match=EM).is_isomorphic() for _, h in reps):
            reps.append((M, g))
    return reps

def bgraph(Bb):  # graph of a 9x9 integer matrix (values as edge labels)
    rows = [tuple(int(v) for v in r) for r in Bb]
    return graph(rows)

lev = pickle.load(open('l1.pkl', 'rb'))
print('complete content classes (PSD partial + row m3 partial passed):', len(lev))
keep = []
stats = {}
for rows in lev:
    Bb = VAL[np.array(rows)]
    lam = np.linalg.eigvalsh(P1 @ Bb.T @ Bb @ P1)[-1]
    psd = lam <= 18 + 1e-9
    mc = m3(Bb.T @ Bb); mr = m3(Bb @ Bb.T)
    k = (psd, mc <= 4, mr <= 4)
    stats[k] = stats.get(k, 0) + 1
    if psd and mc <= 4 and mr <= 4:
        keep.append((rows, Bb, lam, mr, mc))
print('stats (psd, m3col<=4, m3row<=4):', stats)
print('content classes passing all:', len(keep))
bcls = classes([k[1] for k in keep], bgraph)
print('B-bar classes (values only):', len(bcls))
off = 0
for rows, Bb, lam, mr, mc in keep:
    G = Bb.T @ Bb; H = Bb @ Bb.T
    if (G - np.diag(np.diag(G))).max() > 15 or (H - np.diag(np.diag(H))).max() > 15: off += 1
print('content classes violating offdiag<=15:', off)
for rows, Bb, lam, mr, mc in keep:
    print(' lam2=%.3f m3 row/col=%d/%d types=%s' % (lam, mr, mc, sorted(set(tuple(sorted(x for x in rr if x)) for rr in rows))))
# comparison with impl1/B_reps.npy: see cmp_reps.py (impl1 encodes a block as 3T+O)
pickle.dump(keep, open('l1_keep.pkl', 'wb'))
