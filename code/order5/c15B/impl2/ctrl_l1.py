# control: filter a relaxed layer-1 output with the strict conditions and match against the 18 classes
import pickle, sys, numpy as np
from networkx.algorithms.isomorphism import GraphMatcher
from l1enum import VAL, P1, form_rank_on_sum0, graph, NM, EM
lev = pickle.load(open(sys.argv[1], 'rb'))
mine = [graph(list(k[0])) for k in pickle.load(open('l1_keep.pkl', 'rb'))]
lam_l = []; strict = []
for rows in lev:
    Bb = VAL[np.array(rows)]
    lam = np.linalg.eigvalsh(P1 @ Bb.T @ Bb @ P1)[-1]
    mc = form_rank_on_sum0((Bb.T @ Bb) % 3); mr = form_rank_on_sum0((Bb @ Bb.T) % 3)
    lam_l.append((round(lam, 3), mr, mc))
    if lam <= 18 + 1e-9 and mc <= 4 and mr <= 4: strict.append(rows)
hit = set()
for rows in strict:
    g = graph(list(rows))
    h = [i for i, m in enumerate(mine) if GraphMatcher(g, m, node_match=NM, edge_match=EM).is_isomorphic()]
    hit.update(h)
print(len(lev), 'complete classes; strict filter ->', len(strict), '; matched to the 18:', len(hit))
from collections import Counter
print('(m3 row, m3 col) histogram:', Counter((a[1], a[2]) for a in lam_l))
print('lambda2 max:', max(a[0] for a in lam_l))
