# o5det0 step 3: exact m = 1 criterion (signed clique, o5Ainv §4) for the 8 singular B from c15Q, both sides.
# A^+ on ker^perp equals (A + k k^T)^{-1} there (exact, sympy). Vertices: partitions {S0,S1,S2} of sets 1_S ⊥ k with
# d_S = 9/13 - v(S) >= 0, with signs sigma on sets of d > 0. u_S = sigma_S sqrt(d_S); conditions:
#   same partition: (-4/13 - x_ij) = u_i u_j ; different partitions: (1/39 - x_vw) = u_v u_w and |S∩T| <= 5; clique of 13 with sum d = 1.
import sys, json, time, itertools
sys.path.insert(0, ".."); import _prio; _prio.set_priority()
import numpy as np, sympy, networkx as nx
from fractions import Fraction as Fr
t0 = time.time()
C = np.array(list(itertools.combinations(range(27), 9)), dtype=np.int8)
def sgnsq_ok(e, dv, dw, sv, sw):
    # e == sv*sw*sqrt(dv*dw), exact: e^2 == dv*dw and sign
    if e * e != dv * dw: return False
    if e == 0: return True
    return (e > 0) == (sv * sw > 0)
res = []; seen = set()
for k in [17, 19, 64, 66]:
    H = np.load(f'../c15Q/cq/l3/res_{k}.npy').astype(np.int64)
    for j, B in enumerate(H):
        if B.tobytes() in seen: continue
        seen.add(B.tobytes())
        for side, Mx in (('t', B), ('d', B.T)):
            A = 18*np.eye(27, dtype=np.int64) + 5 - Mx.T @ Mx
            kv = sympy.Matrix(A.tolist()).nullspace(); assert len(kv) == 1
            kv = kv[0]; den = sympy.ilcm(*[sympy.fraction(t)[1] for t in kv]); kv = np.array([int(t*den) for t in kv]); kv //= np.gcd.reduce(np.abs(kv))
            S = C[kv[C].sum(1) == 0]
            Pf = np.linalg.pinv(A.astype(float))
            val = np.einsum('ni,ij,nj->n', np.eye(27)[S].sum(1), Pf, np.eye(27)[S].sum(1)) if False else None
            ind = np.zeros((len(S), 27)); ind[np.arange(len(S))[:, None], S] = 1
            val = np.einsum('ni,ij,nj->n', ind, Pf, ind)
            cand = S[val <= 9/13 + 1e-6]
            Ainv = (sympy.Matrix(A.tolist()) + sympy.Matrix(kv.tolist()) * sympy.Matrix(kv.tolist()).T).inv()
            Q = [[Fr(int(sympy.fraction(Ainv[a, b])[0]), int(sympy.fraction(Ainv[a, b])[1])) for b in range(27)] for a in range(27)]
            def ip(s, t): return sum(Q[a][b] for a in s for b in t)
            sets = []; 
            for s in cand:
                s = tuple(int(a) for a in s); v = ip(s, s)
                if v <= Fr(9, 13): sets.append((s, Fr(9, 13) - v))
            sid = {frozenset(s): i for i, (s, d) in enumerate(sets)}
            full = frozenset(range(27)); parts = []
            for i, (s, d) in enumerate(sets):
                if 0 not in s: continue
                rest = sorted(full - set(s))
                for t in itertools.combinations(rest[1:], 8):
                    t1 = frozenset((rest[0],) + t); t2 = full - set(s) - t1
                    if t1 in sid and t2 in sid: parts.append((i, sid[t1], sid[t2]))
            X = {}
            def x(a, b):
                if (a, b) not in X: X[(a, b)] = X[(b, a)] = ip(sets[a][0], sets[b][0])
                return X[(a, b)]
            # vertices: partition + signs
            V = []
            for p in parts:
                for sg in itertools.product((1, -1), repeat=3):
                    if any(sets[a][1] == 0 and sg[i] == -1 for i, a in enumerate(p)): continue
                    if all(sgnsq_ok(Fr(-4, 13) - x(p[i1], p[i2]), sets[p[i1]][1], sets[p[i2]][1], sg[i1], sg[i2]) for i1, i2 in ((0, 1), (0, 2), (1, 2))):
                        V.append((p, sg))
            G = nx.Graph(); G.add_nodes_from(range(len(V)))
            for a, b in itertools.combinations(range(len(V)), 2):
                (p, sp), (q, sq) = V[a], V[b]
                if set(p) & set(q): continue
                ok = True
                for i in range(3):
                    for jj in range(3):
                        if len(set(sets[p[i]][0]) & set(sets[q[jj]][0])) > 5 or not sgnsq_ok(Fr(1, 39) - x(p[i], q[jj]), sets[p[i]][1], sets[q[jj]][1], sp[i], sq[jj]):
                            ok = False; break
                    if not ok: break
                if ok: G.add_edge(a, b)
            mc = max((len(c) for c in nx.find_cliques(G)), default=0)
            r = dict(k=k, j=j, side=side, sets=len(sets), sets_d0=sum(1 for s in sets if s[1] == 0), parts=len(parts),
                     vertices=len(V), edges=G.number_of_edges(), maxclique=mc)
            res.append(r); print(r, round(time.time() - t0, 1), flush=True)
            json.dump(res, open('step3.json', 'w'))
            if time.time() - t0 > 560: sys.exit('time')
