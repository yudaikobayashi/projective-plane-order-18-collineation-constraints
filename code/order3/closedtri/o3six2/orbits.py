"""Decomposition orbits under Aut(f) for a ladder config file.  usage: orbits.py jladH_configs.pkl"""
import sys, pickle
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from networkx.algorithms.isomorphism import GraphMatcher
from jlad_graph import fgraph, nm
g = 6; out = []
for ci, (f, T, sols) in enumerate(pickle.load(open(sys.argv[1], "rb"))):
    G = fgraph(f); auts = list(GraphMatcher(G, G, node_match=nm).isomorphisms_iter())
    keys = {}
    for di, x in enumerate(sols):
        best = None
        for phi in auts:
            ms = []
            for t, mlt in enumerate(x):
                im = tuple(sorted(phi[("e", r) + tuple(T[t][r])][1:] for r in range(g)))
                ms += [im] * mlt
            k = tuple(sorted(ms))
            if best is None or k < best: best = k
        keys.setdefault(best, []).append(di)
    print(f"class {ci}: |Aut f| = {len(auts)}, decompositions {len(sols)}, orbits {len(keys)}", flush=True)
    out.append([v[0] for v in keys.values()])
pickle.dump(out, open(sys.argv[1].replace(".pkl", "_orbreps.pkl"), "wb"))
