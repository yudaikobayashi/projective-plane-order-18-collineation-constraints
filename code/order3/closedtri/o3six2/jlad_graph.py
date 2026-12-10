import networkx as nx
def fgraph(f, g=6):
    G = nx.Graph()
    for t in range(3):
        G.add_node(("k", t), c="cls")
        for a in range(g): G.add_node(("x", t, a), c="x"); G.add_edge(("k", t), ("x", t, a))
    for e, v in f.items():
        G.add_node(("e",) + e, c=f"e{v}")
        for t in range(3): G.add_edge(("e",) + e, ("x", t, e[t]))
    return G
nm = lambda a, b: a["c"] == b["c"]
