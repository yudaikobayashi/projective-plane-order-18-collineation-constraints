# compare my 18 content classes with ../impl1/B_reps.npy (their encoding inferred: code = 3T + O)
import pickle, numpy as np, sys
sys.path.insert(0,'.')
from l1enum import graph, NM, EM
from networkx.algorithms.isomorphism import GraphMatcher
ref = np.load('../impl1/B_reps.npy')
print('values in ref:', sorted(set(ref.ravel().tolist())))
mp = {0:0, 1:1, 2:3, 3:2, 4:4, 6:5}
keep = pickle.load(open('l1_keep.pkl','rb'))
mine = [(k[0], graph(list(k[0]))) for k in keep]
used = set(); found = 0
for R in ref:
    rows = [tuple(mp[int(v)] for v in r) for r in R]
    # sanity: T,O row/col sums 2
    g = graph(rows)
    hits = [i for i,(m,h) in enumerate(mine) if GraphMatcher(g,h,node_match=NM,edge_match=EM).is_isomorphic()]
    found += bool(hits); used.update(hits)
print('ref found among mine:', found, '/', len(ref), '; distinct mine hit:', len(used), '/', len(mine))
