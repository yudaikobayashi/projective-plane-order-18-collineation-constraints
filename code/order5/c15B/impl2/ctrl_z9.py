# control: are the survivors isomorphic to the known Z9:Z3 group matrices (../criterion/data/B_cls*.npy)?
import pickle, numpy as np, networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
def g(B):
    G = nx.Graph()
    for i in range(27): G.add_node(('r', i), t=0); G.add_node(('c', i), t=1)
    for i in range(27):
        for j in range(27):
            if B[i, j]: G.add_edge(('r', i), ('c', j), w=int(B[i, j]))
    return G
iso = lambda a, b: GraphMatcher(a, b, node_match=lambda x, y: x['t'] == y['t'], edge_match=lambda x, y: x['w'] == y['w']).is_isomorphic()
S = pickle.load(open('surv4.pkl', 'rb'))
for k in range(4):
    Z = np.load('../../criterion/data/B_cls%d.npy' % k)
    print('B_cls%d' % k, Z.shape, 'iso to survivors:', [int(iso(g(s), g(Z))) for s in S], ' to transposes:', [int(iso(g(s), g(Z.T))) for s in S])
