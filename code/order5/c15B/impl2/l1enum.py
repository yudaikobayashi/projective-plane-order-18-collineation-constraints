# impl2 layer-1 enumerator (independent; written without reading bfs*.py / lift.py / l2lin.py)
# Row-by-row BFS over unordered sets of block-rows; dedup by invariant hash + networkx VF2 isomorphism
# (row perms x column perms). Cell codes: 0 {}, 1 {1}, 2 {2}, 3 {1,1}, 4 {2,1}, 5 {2,2}.
import sys, time, pickle, itertools
import numpy as np
import networkx as nx
import os
LAM = float(os.environ.get('LAM', '18'))
M3PRUNE = os.environ.get('M3PRUNE', '1') == '1'
from networkx.algorithms.isomorphism import GraphMatcher

VAL = np.array([0, 1, 2, 2, 3, 4])
E2 = [0, 0, 0, 1, 2, 4]
# allowed block-line partitions (as sorted tuples of codes): {2,2}{1}{1}, {2,1}{2,1}, {2,1}{2}{1}, {1,1}{2}{2}
ALLOWED = [tuple(sorted(p)) for p in [(5, 1, 1), (4, 4), (4, 2, 1), (3, 2, 2)]]

def submultiset(a, b):
    b = list(b)
    for x in a:
        if x in b: b.remove(x)
        else: return False
    return True

# precompute all sub-multisets of allowed partitions (column partial states)
OKPART = set()
for p in ALLOWED:
    for r in range(len(p) + 1):
        for c in itertools.combinations(p, r):
            OKPART.add(tuple(sorted(c)))
FULL = set(ALLOWED)

def all_rows():
    rows = set()
    for p in ALLOWED:
        for pos in itertools.permutations(range(9), len(p)):
            r = [0] * 9
            for c, j in zip(p, pos): r[j] = c
            rows.add(tuple(r))
    return sorted(rows)

ROWS = all_rows()
P1 = np.eye(9) - np.ones((9, 9)) / 9

def rank_f3(M):
    M = [list(map(lambda v: int(v) % 3, r)) for r in M]
    n, m = len(M), len(M[0]) if M else 0
    rk = 0
    for c in range(m):
        piv = None
        for r in range(rk, n):
            if M[r][c]: piv = r; break
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = 1 if M[rk][c] == 1 else 2
        M[rk] = [(v * inv) % 3 for v in M[rk]]
        for r in range(n):
            if r != rk and M[r][c]:
                f = M[r][c]
                M[r] = [(a - f * b) % 3 for a, b in zip(M[r], M[rk])]
        rk += 1
    return rk

def form_rank_on_sum0(G):
    k = G.shape[0]
    if k < 2: return 0
    P = np.zeros((k, k - 1), dtype=np.int64)
    for i in range(k - 1):
        P[i, i] = 1; P[k - 1, i] = -1
    return rank_f3(P.T @ G @ P)

def partial_ok(rows):
    Bb = VAL[np.array(rows)]
    k = len(rows)
    # column side PSD (monotone)
    lam = np.linalg.eigvalsh(P1 @ Bb.T @ Bb @ P1)[-1]
    if lam > LAM + 1e-9: return False
    # row side principal submatrix of B B^T <= 18I + 2J
    R = LAM * np.eye(k) + (36 - LAM) / 9 * np.ones((k, k)) - Bb @ Bb.T
    if np.linalg.eigvalsh(R)[0] < -1e-9: return False
    # row-side m3 partial (restriction of form to sum-0 vectors supported on S)
    if M3PRUNE and form_rank_on_sum0((Bb @ Bb.T) % 3) > 4: return False
    return True

def colstates(rows):
    return [tuple(sorted(r[j] for r in rows if r[j])) for j in range(9)]

def invariant(rows):
    rs = [tuple(sorted(r)) for r in rows]
    cs = [tuple(sorted(r[j] for r in rows)) for j in range(9)]
    r2 = sorted(tuple(sorted((r[j], cs[j]) for j in range(9))) for r in rows)
    c2 = sorted(tuple(sorted((rows[i][j], rs[i]) for i in range(len(rows)))) for j in range(9))
    return hash((tuple(r2), tuple(c2)))

def graph(rows):
    G = nx.Graph()
    for i in range(len(rows)): G.add_node(('r', i), t=0)
    for j in range(9): G.add_node(('c', j), t=1)
    for i, r in enumerate(rows):
        for j in range(9):
            if r[j]: G.add_edge(('r', i), ('c', j), w=r[j])
    return G

NM = lambda a, b: a['t'] == b['t']
EM = lambda a, b: a['w'] == b['w']

class Store:
    def __init__(self):
        self.b = {}; self.n = 0
    def add(self, rows):
        h = invariant(rows)
        lst = self.b.setdefault(h, [])
        g = graph(rows)
        for (r2, g2) in lst:
            if GraphMatcher(g, g2, node_match=NM, edge_match=EM).is_isomorphic():
                return False
        lst.append((rows, g)); self.n += 1
        return True
    def items(self):
        for lst in self.b.values():
            for r, g in lst: yield r

def main(log):
    t0 = time.time()
    level = [()]
    hist = []
    for depth in range(1, 10):
        st = Store()
        for rows in level:
            cs = colstates(rows)
            # completeness-preserving branching: some future row must fill an incomplete column j;
            # branch only on rows with r[j] != 0, for the j with the fewest compatible rows
            cand = []
            for r in ROWS:
                ok = True
                for j in range(9):
                    if r[j]:
                        ns = tuple(sorted(cs[j] + (r[j],)))
                        if ns not in OKPART: ok = False; break
                if ok: cand.append(r)
            best = None
            for j in range(9):
                if cs[j] in FULL: continue
                cj = [r for r in cand if r[j]]
                if best is None or len(cj) < len(best): best = cj
            if best is None: continue
            for r in best:
                ok = True
                for j in range(9):
                    if r[j]:
                        ns = tuple(sorted(cs[j] + (r[j],)))
                        if ns not in OKPART: ok = False; break
                if not ok: continue
                nr = tuple(sorted(rows + (r,)))
                if depth == 9 and any(s not in FULL for s in colstates(nr)): continue
                if not partial_ok(nr): continue
                st.add(nr)
        level = list(st.items())
        hist.append(len(level))
        print(f'depth {depth}: {len(level)} classes, {time.time()-t0:.1f}s', file=log, flush=True)
    return level, hist

if __name__ == '__main__':
    out = sys.argv[1]
    with open(out + '.log', 'w') as log:
        level, hist = main(log)
        pickle.dump(level, open(out + '.pkl', 'wb'))
        print('done', hist, file=log, flush=True)
