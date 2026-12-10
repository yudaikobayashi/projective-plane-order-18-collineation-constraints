"""Group J = 32 configurations (f, decomposition) up to paratopy: colored graph on row/col/sym vertices + entry vertices
(color = multiplicity); class vertices tie the 3 coordinate types so that conjugacy is allowed."""
import sys, pickle, itertools
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
from j32 import fmap
g = 6
reps = pickle.load(open("mainreps.pkl", "rb")); found = pickle.load(open("j32_configs.pkl", "rb"))
def fgraph(f, extra=None):
    G = nx.Graph()
    for t in range(3):
        G.add_node(("k", t), c="cls")
        for a in range(g): G.add_node(("x", t, a), c="x"); G.add_edge(("k", t), ("x", t, a))
    for e, v in f.items():
        G.add_node(("e",) + e, c=f"e{v}")
        for t in range(3): G.add_edge(("e",) + e, ("x", t, e[t]))
    return G
nm = lambda a, b: a["c"] == b["c"]
F = [fmap(reps[li], *it, k) for (li, it, k, T, sols) in found]
Gs = [fgraph(f) for f in F]
cls = []
for i, G in enumerate(Gs):
    for c in cls:
        if nx.is_isomorphic(Gs[c[0]], G, node_match=nm): c.append(i); break
    else: cls.append([i])
print("f-classes:", cls)
# for each f-class rep: automorphisms -> act on decompositions (multisets of transversals as entry-sets)
out = []
for c in cls:
    i = c[0]; li, it, k, T, sols = found[i]; G = Gs[i]
    auts = list(GraphMatcher(G, G, node_match=nm).isomorphisms_iter())
    def dec_key(x, phi):
        ms = []
        for t, mlt in enumerate(x):
            ents = [(r,) + T[t][r] for r in range(g)]
            im = []
            for e in ents:
                ne = phi[("e",) + e]; im.append(ne[1:])
            ms += [tuple(sorted(im))] * mlt
        return tuple(sorted(ms))
    ident = {v: v for v in G}
    keys = {}
    for di, x in enumerate(sols):
        canon = min(dec_key(x, phi) for phi in auts)
        keys.setdefault(canon, []).append(di)
    print(f"f-class rep cfg {i}: |Aut| = {len(auts)}, decompositions {len(sols)} -> orbits {len(keys)}: reps {[v[0] for v in keys.values()]}", flush=True)
    out.append((i, [v[0] for v in keys.values()]))
pickle.dump(out, open("j32_reps.pkl", "wb"))
