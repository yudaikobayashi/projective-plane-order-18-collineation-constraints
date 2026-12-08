import pickle, glob, numpy as np, networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
res = []
for f in glob.glob('l1lift3_res_*.pkl'): res += pickle.load(open(f, 'rb'))
surv = [r for r in res if r[2] and r[3]]
print('PSD&rank&disc survivors:', len(surv), 'classes', sorted(set(r[0] for r in surv)), [r[4] for r in surv])
def g(B):
    G = nx.Graph()
    for i in range(27): G.add_node(('r', i), t=0); G.add_node(('c', i), t=1)
    for i in range(27):
        for j in range(27):
            if B[i, j]: G.add_edge(('r', i), ('c', j), w=int(B[i, j]))
    return G
iso = lambda a, b: GraphMatcher(a, b, node_match=lambda x, y: x['t'] == y['t'], edge_match=lambda x, y: x['w'] == y['w']).is_isomorphic()
ref = np.load('../impl1/B_reps_lift.npy')
gm = [g(r[1]) for r in surv]; gr = [g(R) for R in ref]
print('mine pairwise iso classes:', len({min(j for j in range(len(gm)) if iso(gm[i], gm[j])) for i in range(len(gm))}))
print('ref pairwise iso classes:', len({min(j for j in range(len(gr)) if iso(gr[i], gr[j])) for i in range(len(gr))}))
print('match matrix mine x ref:'); print(np.array([[int(iso(a, b)) for b in gr] for a in gm]))
# also transposed iso (dual)
print('mine vs ref^T:', [[int(iso(a, g(R.T))) for R in ref] for a in gm][0])
pickle.dump([r[1] for r in surv], open('surv4.pkl', 'wb'))
