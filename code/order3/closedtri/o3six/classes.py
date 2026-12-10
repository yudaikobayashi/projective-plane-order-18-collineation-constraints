import sys, pickle
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
from lslib import reduced, transversals, graph
g = 6
def hascover(L, T, lam=3):
    m = cp_model.CpModel(); x = [m.NewIntVar(0, lam, "") for _ in T]
    for i in range(g):
        for j in range(g): m.Add(sum(x[k] for k, p in enumerate(T) if p[i] == j) == lam)
    s = cp_model.CpSolver(); s.parameters.num_workers = 1
    return s.Solve(m) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
reps = []
nm = lambda a, b: a["c"] == b["c"]
allc = 0
for L in reduced(g):
    T = transversals(L)
    if not hascover(L, T): continue
    allc += 1
    G = graph(L)
    h = nx.weisfeiler_lehman_graph_hash(G, node_attr="c", iterations=4)
    for (L2, G2, h2, n) in reps:
        if h2 == h and GraphMatcher(G, G2, node_match=nm).is_isomorphic():
            n[0] += 1; break
    else:
        reps.append((L, G, h, [1]))
print("squares with cover:", allc, " main classes:", len(reps))
for L, G, h, n in reps:
    print(n[0], len(transversals(L)), L)
pickle.dump([r[0] for r in reps], open("reps.pkl", "wb"))
