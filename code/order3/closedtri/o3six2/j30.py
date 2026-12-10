"""J = 30 configurations: L (main-class reps, superset), H = 2x3 / 3x2 / 3x3-minus-a-transversal placement, non-pure fillings h of H
with L's row/col symbol sets (complete by holefill.py).  Keep f with an 18-transversal decomposition; dedupe f up to paratopy."""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
import networkx as nx
from j32 import transversals, decomps
def fgraph(f):
    G = nx.Graph()
    for t in range(3):
        G.add_node(("k", t), c="cls")
        for a in range(6): G.add_node(("x", t, a), c="x"); G.add_edge(("k", t), ("x", t, a))
    for e, v in f.items():
        G.add_node(("e",) + e, c=f"e{v}")
        for t in range(3): G.add_edge(("e",) + e, ("x", t, e[t]))
    return G
nm = lambda a, b: a["c"] == b["c"]
g = 6
reps = pickle.load(open("mainreps.pkl", "rb"))
def placements():
    for R in itertools.combinations(range(g), 2):
        for C in itertools.combinations(range(g), 3):
            yield [(r, c) for r in R for c in C]; yield [(c, r) for r in R for c in C]
    for R in itertools.combinations(range(g), 3):
        for C in itertools.combinations(range(g), 3):
            for p in itertools.permutations(C):
                yield [(R[i], C[j]) for i in range(3) for j in range(3) if C[j] != p[i]]
def fillings(L, H):
    rows = sorted({r for r, c in H}); cols = sorted({c for r, c in H})
    Rs = {r: sorted(L[r][c] for c in cols if (r, c) in H) for r in rows}; Cs = {c: sorted(L[r][c] for r in rows if (r, c) in H) for c in cols}
    m = cp_model.CpModel(); h = {(r, c, s): m.NewIntVar(0, 2, "") for (r, c) in H for s in range(g) if s in Rs[r] and s in Cs[c]}
    for (r, c) in H: m.Add(sum(v for k, v in h.items() if k[:2] == (r, c)) == 3)
    for r in rows:
        for s in Rs[r]: m.Add(sum(v for k, v in h.items() if k[0] == r and k[2] == s) == 3)
    for c in cols:
        for s in Cs[c]: m.Add(sum(v for k, v in h.items() if k[1] == c and k[2] == s) == 3)
    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(s): super().__init__(); s.sols = []
        def on_solution_callback(s): s.sols.append({k: s.Value(v) for k, v in h.items() if s.Value(v)})
    cb = CB(); sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
    sv.Solve(m, cb); return cb.sols
if __name__ == "__main__":
    t0 = time.time(); classes = []  # (graph, f, T, decs)
    seenf = set(); nf = nd = 0
    for li, L in enumerate(reps):
        for H in placements():
            Hs = set(H)
            for hh in fillings(L, H):
                f = {(r, c, L[r][c]): 3 for r in range(g) for c in range(g) if (r, c) not in Hs}; f.update(hh)
                key = tuple(sorted(f.items()))
                if key in seenf: continue
                seenf.add(key); nf += 1
                T = transversals(f); st, sols = decomps(f, T, enum=False, limit=1)
                if not sols: continue
                nd += 1; G = fgraph(f)
                if any(nx.is_isomorphic(G2, G, node_match=nm) for G2, *_ in classes): continue
                st, sols = decomps(f, T)
                classes.append((G, f, T, sols))
                print(f"rep {li}: new f-class #{len(classes)-1}, decompositions {len(sols)}  ({time.time()-t0:.0f}s)", flush=True)
        print(f"rep {li} done: f tried {nf}, decomposable {nd}, classes {len(classes)} ({time.time()-t0:.0f}s)", flush=True)
    pickle.dump([(f, T, sols) for G, f, T, sols in classes], open("j30_configs.pkl", "wb"))
