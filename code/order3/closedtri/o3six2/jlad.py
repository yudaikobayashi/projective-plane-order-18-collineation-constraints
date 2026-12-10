"""Ladder step: J = 36 - h.  (1) all non-pure patterns H (h cells, every used row/col has >= 2 cells), up to row/col perms;
(2) completability: every admissible non-pure filling of H (abstract symbols) has a Latin filling with the same row/col sets;
(3) for every main-class rep L and every placement of every pattern, every non-pure filling with L's sets -> f;
keep f with an 18-transversal decomposition; dedupe up to paratopy.   usage: jlad.py h"""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
import networkx as nx
from j32 import transversals, decomps
g = 6; h = int(sys.argv[1])
def fgraph(f):
    G = nx.Graph()
    for t in range(3):
        G.add_node(("k", t), c="cls")
        for a in range(g): G.add_node(("x", t, a), c="x"); G.add_edge(("k", t), ("x", t, a))
    for e, v in f.items():
        G.add_node(("e",) + e, c=f"e{v}")
        for t in range(3): G.add_edge(("e",) + e, ("x", t, e[t]))
    return G
nm = lambda a, b: a["c"] == b["c"]
def canon_pat(H):
    best = None
    for rp in itertools.permutations(range(g)):
        H1 = [(rp[r], c) for r, c in H]
        # sort columns by their row-sets for a cheap canonical form
        cols = sorted(range(g), key=lambda c: sorted(r for r, cc in H1 if cc == c))
        pos = {c: i for i, c in enumerate(cols)}
        k = tuple(sorted((r, pos[c]) for r, c in H1))
        if best is None or k < best: best = k
    return best
def patterns():
    cells = [(r, c) for r in range(g) for c in range(g)]; out = set()
    def rec(k, start, H, rc, cc):
        if k == h:
            if all(x in (0,) or x >= 2 for x in rc) and all(x in (0,) or x >= 2 for x in cc): out.add(canon_pat(H))
            return
        for i in range(start, len(cells)):
            r, c = cells[i]
            # restrict to first few rows/cols used in order (rows/cols are interchangeable): row r only if r <= max used + 1
            if r > max([x for x, _ in H], default=-1) + 1: break
            if c > max([y for _, y in H], default=-1) + 1: continue
            rc[r] += 1; cc[c] += 1; rec(k + 1, i + 1, H + [(r, c)], rc, cc); rc[r] -= 1; cc[c] -= 1
    rec(0, 0, [], [0]*g, [0]*g); return sorted(out)
def nonpure_fillings(H, Rs=None, Cs=None, all_sets=False):
    rows = sorted({r for r, c in H}); cols = sorted({c for r, c in H}); S = range(g)
    if not all_sets and any(len(set(Rs[r]) & set(Cs[c])) < 2 for (r, c) in H): return []   # a non-pure cell needs 2 allowed symbols
    m = cp_model.CpModel(); hv = {}
    for (r, c) in H:
        for s in S:
            if all_sets or (s in Rs[r] and s in Cs[c]): hv[r, c, s] = m.NewIntVar(0, 2, "")
    for (r, c) in H: m.Add(sum(v for k, v in hv.items() if k[:2] == (r, c)) == 3)
    if all_sets:
        yr = {(r, s): m.NewBoolVar("") for r in rows for s in S}; yc = {(c, s): m.NewBoolVar("") for c in cols for s in S}
        for r in rows:
            for s in S: m.Add(sum(v for k, v in hv.items() if k[0] == r and k[2] == s) == 3 * yr[r, s])
        for c in cols:
            for s in S: m.Add(sum(v for k, v in hv.items() if k[1] == c and k[2] == s) == 3 * yc[c, s])
    else:
        for r in rows:
            for s in Rs[r]: m.Add(sum(v for k, v in hv.items() if k[0] == r and k[2] == s) == 3)
        for c in cols:
            for s in Cs[c]: m.Add(sum(v for k, v in hv.items() if k[1] == c and k[2] == s) == 3)
    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(s): super().__init__(); s.sols = []
        def on_solution_callback(s): s.sols.append({k: s.Value(v) for k, v in hv.items() if s.Value(v)})
    cb = CB(); sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
    sv.Solve(m, cb); return cb.sols
def latin_fill_exists(H, hh):
    rows = sorted({r for r, c in H}); cols = sorted({c for r, c in H})
    R = {r: sorted({k[2] for k in hh if k[0] == r}) for r in rows}; C = {c: sorted({k[2] for k in hh if k[1] == c}) for c in cols}
    m = cp_model.CpModel(); v = {(r, c, s): m.NewBoolVar("") for (r, c) in H for s in set(R[r]) & set(C[c])}
    for (r, c) in H: m.AddExactlyOne([x for k, x in v.items() if k[:2] == (r, c)])
    for r in rows:
        for s in R[r]: m.AddExactlyOne([x for k, x in v.items() if k[0] == r and k[2] == s])
    for c in cols:
        for s in C[c]: m.AddExactlyOne([x for k, x in v.items() if k[1] == c and k[2] == s])
    return cp_model.CpSolver().Solve(m) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
if __name__ == "__main__":
    t0 = time.time(); pats = patterns(); print(f"h={h}: patterns {len(pats)}: {pats}", flush=True)
    for P in pats:
        fl = nonpure_fillings(list(P), all_sets=True); bad = sum(1 for hh in fl if not latin_fill_exists(list(P), hh))
        print(f"  pattern {P}: abstract non-pure fillings {len(fl)}, not Latin-completable {bad}", flush=True)
        assert bad == 0, "completability fails: generation from L is incomplete"
    reps = pickle.load(open("mainreps.pkl", "rb")); classes = []; seenf = set(); nf = nd = 0
    for li, L in enumerate(reps):
        for P in pats:
            for rp in itertools.permutations(range(g)):
                for cp in itertools.permutations(range(g)):
                    pass
                break
        # placements: all images of each pattern under row/col perms (dedupe as cell sets)
        places = set()
        for P in pats:
            prow = sorted({r for r, c in P}); pcol = sorted({c for r, c in P})
            for R in itertools.permutations(range(g), len(prow)):
                for Cc in itertools.permutations(range(g), len(pcol)):
                    mr = dict(zip(prow, R)); mc = dict(zip(pcol, Cc))
                    places.add(frozenset((mr[r], mc[c]) for r, c in P))
        for Hs in places:
            H = sorted(Hs); rows = sorted({r for r, c in H}); cols = sorted({c for r, c in H})
            Rs = {r: sorted(L[r][c] for c in cols if (r, c) in Hs) for r in rows}; Cs = {c: sorted(L[r][c] for r in rows if (r, c) in Hs) for c in cols}
            for hh in nonpure_fillings(H, Rs, Cs):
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
                print(f"rep {li}: new f-class #{len(classes)-1}, decompositions {len(sols)} ({time.time()-t0:.0f}s)", flush=True)
        print(f"rep {li} done: placements {len(places)}, f tried {nf}, decomposable {nd}, classes {len(classes)} ({time.time()-t0:.0f}s)", flush=True)
    pickle.dump([(f, T, sols) for G, f, T, sols in classes], open(f"jlad{h}_configs.pkl", "wb"))
    print("DONE", flush=True)
