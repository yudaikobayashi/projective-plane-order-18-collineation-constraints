"""Analyse the stage-2 output for r_K = 5: classes up to row perm / col perm / transpose, r_K, (2^9), small kernel
words (type A = invariant 3-arc), mod-2 weight polynomial, positive control vs o19Klist, and the transpose
consistency check (column classes that gave cliques == row/column classes of the K found).
usage: python analyze5.py r5   (reads r5_out/c*.txt, r5_done.txt; writes r5_classes.json, K_r5_all.txt)"""
import sys, os, glob, json, subprocess, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _prio; _prio.below_normal()
import numpy as np
from common import readK, valid, rank3, small_words, classify as wclass
import networkx as nx
from networkx.algorithms import isomorphism as iso
def graph(A):  # same construction as o19rK/classify.py
    G = nx.Graph()
    for i in range(17): G.add_node(('r', i), c='x'); G.add_node(('c', i), c='x')
    for i in range(17):
        for j in range(17):
            if A[i, j]: G.add_edge(('r', i), ('c', j), w=int(A[i, j]))
    return G
def inv(A):
    rs = sorted(tuple(sorted(r)) for r in A.tolist()); cs = sorted(tuple(sorted(r)) for r in A.T.tolist())
    return str(sorted([rs, cs]))
def same(A, B):
    return iso.GraphMatcher(graph(A), graph(B), node_match=lambda a, b: a['c'] == b['c'],
                            edge_match=lambda a, b: a['w'] == b['w']).is_isomorphic()
def has29(A):
    t = tuple([0]*8 + [2]*9)
    return any(tuple(sorted(r)) == t for r in A.tolist()) or any(tuple(sorted(r)) == t for r in A.T.tolist())
from pts import col_points, multiset_line

tag = sys.argv[1] if len(sys.argv) > 1 else 'r5'
lines = []
cls_of_line = []
for fn in sorted(glob.glob(f'{tag}_out/c*.txt'), key=lambda s: int(s.split('c')[-1][:-4])):
    ci = int(fn.split('c')[-1][:-4])
    for l in open(fn):
        if l.strip():
            lines.append(l.strip()); cls_of_line.append(ci)
done = [l.split() for l in open(f'{tag}_done.txt') if l.startswith('cls')]
print('classes done', len(done), 'signings', sum(int(d[3]) for d in done), 'cliques', sum(int(d[5]) for d in done),
      'nodes', sum(int(d[7]) for d in done), 'drop29', sum(int(d[9]) for d in done))
print('K lines', len(lines))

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

reps = {}
for l, ci in zip(lines, cls_of_line):
    A = readK(l); assert valid(A)
    key = inv(A); L = reps.setdefault(key, [])
    for rec in L:
        if same(A, rec['A']) or same(A.T, rec['A']):
            rec['n'] += 1; rec['from'].add(ci); break
    else:
        L.append({'A': A, 'n': 1, 'from': {ci}})
classes = [r for L in reps.values() for r in L]
print('classes', len(classes))

# canonical multiset classes of rows / columns
ms = []
for r in classes:
    for M in (r['A'], r['A'].T):
        ph, rk = col_points(M); ms.append(multiset_line(ph, rk) if rk == 5 else None)
with open(f'{tag}_ms.txt', 'w') as f:
    for x in ms: f.write((x or ','.join(['0'] * 121)) + '\n')
subprocess.run(['./gen.exe', 'c', '5', f'{tag}_ms.txt', f'{tag}_ms_canon.txt'], check=True)
idx = {l.split()[0]: i for i, l in enumerate(open('cls5_sorted.txt'))}
canon = [l.split()[0] for l in open(f'{tag}_ms_canon.txt')]

known = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'known', 'classes.json')))
kn = [(k['cls'], np.array([[int(c) for c in k['rep'][17 * i:17 * i + 17]] for i in range(17)])) for k in known]
out = []
for t, r in enumerate(classes):
    A = r['A']
    rec = {'id': t, 'K': ','.join(''.join(map(str, x)) for x in A.tolist()), 'r3': rank3(A), 'has29': has29(A),
           'n_found': r['n'], 'found_from_colclass': sorted(r['from']),
           'colclass': idx.get(canon[2 * t]) if ms[2 * t] else None,
           'rowclass': idx.get(canon[2 * t + 1]) if ms[2 * t + 1] else None,
           'maxmult_col': None, 'maxmult_row': None}
    for side in ('row', 'col'):
        cnt = {}
        for S, s in small_words(A, side):
            c = wclass(A, side, S, s); cnt[c] = cnt.get(c, 0) + 1
        rec['words_' + side] = cnt
    rec['typeA'] = rec['words_row'].get('A', 0) + rec['words_col'].get('A', 0)
    rec['mod2_ok'] = wenum(A) == E2 and wenum(A.T) == E2
    rec['rowtypes'] = sorted(collections.Counter(tuple(sorted(collections.Counter(x).items())) for x in (A % 3).tolist()).items()).__repr__()
    rec['known'] = [c for c, B in kn if inv(B) == inv(A) and (same(A, B) or same(A.T, B))]
    out.append(rec)
json.dump(out, open(f'{tag}_classes.json', 'w'), indent=0)
with open(f'K_{tag}_all.txt', 'w') as f:
    for r in out: f.write(r['K'] + '\n')
cliq_from = sorted(int(d[1]) for d in done if int(d[5]) > 0)
rc = sorted({r['colclass'] for r in out} | {r['rowclass'] for r in out}, key=lambda x: -1 if x is None else x)
print('transpose consistency: colclasses with cliques', cliq_from, '\n  row/col classes of found K', rc, '\n  equal:', cliq_from == rc)
for r in out:
    print(r['id'], 'r3', r['r3'], '29', r['has29'], 'n', r['n_found'], 'col/row', r['colclass'], r['rowclass'],
          'A', r['typeA'], 'mod2', r['mod2_ok'], 'known', r['known'], r['words_row'], r['words_col'])
print('known r_K=5 (2^9)-free classes re-found:', sorted(c for r in out for c in r['known']))
