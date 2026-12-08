# final checks for complete 9x9 content matrices (codes 0..6), own implementation
import numpy as np, networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher, categorical_edge_match
from common import *
def oq_side(Bb):
    """Bb: 9x9 Bbar; rows carry labels. True iff labels b in C^4 exist for every row with
    Gram(rows)+Gram(b) = 18I+14J (sums (9,9,9) follow)."""
    lab = root_labels()
    for i in range(9):
        lab = extend_labels(*lab, Bb[:i], Bb[i])
        if lab is None: return False, 0
    assert (lab[3] == 9).all()
    return True, len(lab[0])
def rank3(M):
    M = [list(map(int, r)) for r in np.asarray(M) % 3]; r = 0
    rows, cols = len(M), len(M[0]) if M else 0
    for c in range(cols):
        p = next((i for i in range(r, rows) if M[i][c]), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; inv = M[r][c]  # 1 or 2, self-inverse mod 3
        M[r] = [(x*inv) % 3 for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(a - f*b) % 3 for a, b in zip(M[i], M[r])]
        r += 1
    return r
X0 = np.array([[1 if i==j else (-1 if i==j+1 else 0) for j in range(8)] for i in range(9)])  # basis of 1-perp: e_j - e_{j+1}
def m3e(M):
    m3 = rank3(X0.T @ M @ X0); dimMX = rank3(M @ X0)
    return m3, dimMX - m3
def lam2(M):
    P1 = np.eye(9) - np.ones((9,9))/9
    return np.linalg.eigvalsh(P1 @ M @ P1)[-1]
def graph(C):
    G = nx.Graph()
    for i in range(9): G.add_node(('r',i), s=0)
    for j in range(9): G.add_node(('c',j), s=1)
    for i in range(9):
        for j in range(9):
            if C[i][j]: G.add_edge(('r',i),('c',j), t=int(C[i][j]))
    return G
def classes(mats):
    """group 9x9 code matrices by S9 x S9 isomorphism (rows<->rows, cols<->cols)."""
    reps = {}  # hash -> list of (graph, idx)
    cls = []
    em = categorical_edge_match('t', None); nm = lambda a,b: a['s']==b['s']
    for idx, C in enumerate(mats):
        G = graph(C); h = nx.weisfeiler_lehman_graph_hash(G, edge_attr='t', node_attr='s', iterations=4)
        found = None
        for (H, ci) in reps.get(h, []):
            if GraphMatcher(G, H, node_match=nm, edge_match=em).is_isomorphic():
                found = ci; break
        if found is None:
            found = len(cls); cls.append([]); reps.setdefault(h, []).append((G, found))
        cls[found].append(idx)
    return cls
