import itertools
import networkx as nx

def reduced(g):
    L = [[None]*g for _ in range(g)]
    for j in range(g): L[0][j] = j
    for i in range(g): L[i][0] = i
    cells = [(i, j) for i in range(1, g) for j in range(1, g)]
    def rec(k):
        if k == len(cells):
            yield tuple(tuple(r) for r in L); return
        i, j = cells[k]
        used = set(L[i][:j]) | {L[r][j] for r in range(i)}
        for s in range(g):
            if s not in used:
                L[i][j] = s
                yield from rec(k+1)
        L[i][j] = None
    yield from rec(0)

def transversals(L):
    g = len(L)
    return [p for p in itertools.permutations(range(g)) if len({L[i][p[i]] for i in range(g)}) == g]

def graph(L, conj=True):
    """cells + row/col/sym vertices; isomorphism = isotopy (+ conjugacy if conj)."""
    g = len(L); G = nx.Graph()
    for t in range(3):
        for a in range(g): G.add_node(("x", t, a), c=("line" if conj else t))
    for i in range(g):
        for j in range(g):
            G.add_node(("c", i, j), c="cell")
            for t, a in enumerate((i, j, L[i][j])): G.add_edge(("c", i, j), ("x", t, a))
    if conj:  # tie class vertices together via 3 class nodes
        for t in range(3):
            G.add_node(("k", t), c="cls")
            for a in range(g): G.add_edge(("k", t), ("x", t, a))
    return G
