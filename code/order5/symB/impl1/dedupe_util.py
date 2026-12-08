import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
def graph(B):
    g=nx.Graph()
    for i in range(27): g.add_node(('r',i),s=0); g.add_node(('c',i),s=1)
    for i in range(27):
        for j in range(27):
            if B[i,j]: g.add_edge(('r',i),('c',j),v=int(B[i,j]))
    return g
def iso(g,h):
    return GraphMatcher(g,h,node_match=lambda a,b:a['s']==b['s'],edge_match=lambda a,b:a['v']==b['v']).is_isomorphic()
