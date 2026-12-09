"""Analyse the stage-2 output for r_K = R (default 6): classes up to row perm / col perm / transpose (VF2), r_K, (2^9),
small kernel words (type A = invariant 3-arc), mod-2 weight polynomial, positive control vs o19Klist, lower-rank K found
inside the run vs the r_K = 4 / 5 lists, transpose consistency (column classes giving rank-R cliques == row/col classes of
the rank-R K found).  usage: python analyze6.py tag R classfile   (reads {tag}_out/c*.txt, {tag}_done.txt)"""
import sys, os, glob, json, subprocess, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _prio; _prio.below_normal()
import numpy as np
from common import readK, valid, rank3, small_words, classify as wclass
import networkx as nx
from networkx.algorithms import isomorphism as iso
from pts import col_points, multiset_line
def graph(A):
    G = nx.Graph()
    for i in range(17): G.add_node(('r', i), c='x'); G.add_node(('c', i), c='x')
    for i in range(17):
        for j in range(17):
            if A[i, j]: G.add_edge(('r', i), ('c', j), w=int(A[i, j]))
    return G
def _wl(A, rounds=3):
    """colour refinement on the weighted bipartite graph rows/cols; invariant under row and column permutations"""
    rc = [0] * 17; cc = [0] * 17; L = A.tolist(); T = A.T.tolist()
    for _ in range(rounds):
        nr = [hash((rc[i], tuple(sorted((L[i][j], cc[j]) for j in range(17))))) for i in range(17)]
        nc = [hash((cc[j], tuple(sorted((T[j][i], rc[i]) for i in range(17))))) for j in range(17)]
        rc, cc = nr, nc
    return (tuple(sorted(rc)), tuple(sorted(cc)))
_invcache = {}
def inv(A):
    """invariant under row perm, col perm and transpose (WL colour refinement, both orientations)"""
    k = A.tobytes()
    if k not in _invcache:
        a, b = _wl(A), _wl(A.T)
        _invcache[k] = str(min(a, b))
    return _invcache[k]
def same(A, B):
    return iso.GraphMatcher(graph(A), graph(B), node_match=lambda a, b: a['c'] == b['c'],
                            edge_match=lambda a, b: a['w'] == b['w']).is_isomorphic()
def has29(A):
    t = tuple([0]*8 + [2]*9)
    return any(tuple(sorted(r)) == t for r in A.tolist()) or any(tuple(sorted(r)) == t for r in A.T.tolist())
def wenum(M):
    A = (np.array(M).T % 2).astype(np.uint8).tolist(); basis = []
    for v in A:
        x = int(''.join(map(str, v)), 2)
        for b in basis: x = min(x, x ^ b)
        if x: basis.append(x)
    cnt = collections.Counter()
    for k in range(1 << len(basis)):
        x = 0
        for i, b in enumerate(basis):
            if k >> i & 1: x ^= b
        cnt[bin(x).count('1')] += 1
    return dict(sorted(cnt.items()))
E2 = {0: 1, 4: 17, 8: 187, 12: 51}
def find_class(A, lst):
    for i, B in enumerate(lst):
        if inv(A) == inv(B) and (same(A, B) or same(A.T, B)): return i
    return None

tag, R, cf = sys.argv[1], int(sys.argv[2]), sys.argv[3]
lines, cls_of_line = [], []
_doneset = {int(l.split()[1]) for l in open(f'{tag}_done.txt') if l.startswith('cls')}
for fn in sorted(glob.glob(f'{tag}_out/c*.txt'), key=lambda s: int(os.path.basename(s)[1:-4])):
    ci = int(os.path.basename(fn)[1:-4])
    if ci not in _doneset: continue  # only finished classes
    for l in open(fn):
        if l.strip(): lines.append(l.strip()); cls_of_line.append(ci)
done = list({l.split()[1]: l.split() for l in open(f'{tag}_done.txt') if l.startswith('cls')}.values())  # dedup by class
print('classes done', len(done), 'signings', sum(int(d[3]) for d in done), 'cliques', sum(int(d[5]) for d in done),
      'nodes', sum(int(d[7]) for d in done), 'drop29', sum(int(d[9]) for d in done))
print('K lines', len(lines), flush=True)
reps = {}
for l, ci in zip(lines, cls_of_line):
    A = readK(l); assert valid(A)
    L = reps.setdefault(inv(A), [])
    for rec in L:
        if same(A, rec['A']) or same(A.T, rec['A']):
            rec['n'] += 1; rec['from'].add(ci); break
    else:
        L.append({'A': A, 'n': 1, 'from': {ci}})
classes = [r for L in reps.values() for r in L]
classes.sort(key=lambda r: (rank3(r['A']), min(r['from'])))
print('classes', len(classes), 'by rank', collections.Counter(rank3(r['A']) for r in classes), flush=True)
# row / column multiset classes for the rank-R ones
ms = []
for r in classes:
    for M in (r['A'], r['A'].T):
        ph, rk = col_points(M); ms.append(multiset_line(ph, rk) if rk == R else None)
NPR = (3**R - 1) // 2
with open(f'{tag}_ms.txt', 'w') as f:
    for x in ms: f.write((x or ','.join(['0'] * NPR)) + '\n')
subprocess.run(['./gen7.exe', 'c', str(R), f'{tag}_ms.txt', f'{tag}_ms_canon.txt'], check=True)
idx = {l.split()[0]: i for i, l in enumerate(l for l in open(cf) if not l.startswith('#'))}
canon = [l.split()[0] for l in open(f'{tag}_ms_canon.txt')]
known = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'known', 'classes.json')))
kn = [(k['cls'], np.array([[int(c) for c in k['rep'][17 * i:17 * i + 17]] for i in range(17)])) for k in known]
low = {4: [readK(l.split()[-1]) for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'K_r4_all.txt')) if l.strip()],
       5: [readK(l.split()[-1]) for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'K_r5_all.txt')) if l.strip()]}
out = []
for t, r in enumerate(classes):
    A = r['A']; rk = rank3(A)
    rec = {'id': t, 'K': ','.join(''.join(map(str, x)) for x in A.tolist()), 'r3': rk, 'has29': has29(A),
           'n_found': r['n'], 'found_from_colclass': sorted(r['from']),
           'colclass': idx.get(canon[2 * t]) if ms[2 * t] else None,
           'rowclass': idx.get(canon[2 * t + 1]) if ms[2 * t + 1] else None}
    for side in ('row', 'col'):
        cnt = {}
        for S, s in small_words(A, side):
            c = wclass(A, side, S, s); cnt[c] = cnt.get(c, 0) + 1
        rec['words_' + side] = cnt
    rec['typeA'] = rec['words_row'].get('A', 0) + rec['words_col'].get('A', 0)
    rec['mod2_ok'] = wenum(A) == E2 and wenum(A.T) == E2
    rec['known'] = [c for c, B in kn if inv(B) == inv(A) and (same(A, B) or same(A.T, B))]
    rec['lowlist_index'] = find_class(A, low[rk]) if rk in low else None
    out.append(rec)
json.dump(out, open(f'{tag}_classes.json', 'w'), indent=0)
top = [r for r in out if r['r3'] == R]
with open(f'K_{tag}_all.txt', 'w') as f:
    for r in top: f.write(r['K'] + '\n')
with open(f'K_{tag}_open.txt', 'w') as f:
    for r in top:
        if r['typeA'] == 0 and r['mod2_ok'] and not r['has29']: f.write(r['K'] + '\n')
cliq_from = sorted({c for r in top for c in r['found_from_colclass']})
rc = sorted({r['colclass'] for r in top} | {r['rowclass'] for r in top}, key=lambda x: -1 if x is None else x)
print('transpose consistency: colclasses giving rank-R K', len(cliq_from), 'row/col classes of rank-R K', len(rc), 'equal:', cliq_from == rc)
print('rank-R classes', len(top), 'typeA', sum(r['typeA'] > 0 for r in top), 'mod2 fail', sum(not r['mod2_ok'] for r in top),
      'has29', sum(r['has29'] for r in top), 'open', sum(r['typeA'] == 0 and r['mod2_ok'] and not r['has29'] for r in top))
for k in sorted(low):
    f = [r for r in out if r['r3'] == k]
    print(f'lower rank {k}: {len(f)} classes found, all in r_K={k} list: {all(r["lowlist_index"] is not None for r in f)}, indices {sorted(r["lowlist_index"] for r in f if r["lowlist_index"] is not None)}')
print('known re-found:', sorted(c for r in out for c in r['known']))
for r in out:
    print(r['id'], 'r3', r['r3'], 'n', r['n_found'], 'col/row', r['colclass'], r['rowclass'], 'A', r['typeA'], 'mod2', r['mod2_ok'],
          'known', r['known'], 'low', r['lowlist_index'], r['words_row'], r['words_col'])
