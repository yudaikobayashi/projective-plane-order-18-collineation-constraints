"""Dedupe K's (file with 17 comma-separated 17-digit rows per line) up to row perm, col perm, transpose.
Reports per class: r_K, has (2^9), kernel small-word types, and membership in o19Klist/classes.json.
usage: python classify.py k4_all.txt out.json"""
import os, sys, json
import _prio; _prio.below_normal()
import numpy as np, networkx as nx
from networkx.algorithms import isomorphism as iso
from common import readK, valid, rank3, small_words, classify as wclass
def graph(A):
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
reps = {}   # inv -> list of reps
seen = set(); n = 0
for line in open(sys.argv[1]):
    if not line.strip(): continue
    if line in seen: continue
    seen.add(line); n += 1
    A = readK(line); assert valid(A)
    key = inv(A); L = reps.setdefault(key, [])
    if not any(same(A, B) for B in L): L.append(A)
classes = [A for L in reps.values() for A in L]
known = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'known', 'classes.json')))
kn = [(k['cls'], np.array([[int(c) for c in k['rep'][17*i:17*i+17]] for i in range(17)])) for k in known]
out = []
for A in classes:
    rec = {'K': ','.join(''.join(map(str, r)) for r in A.tolist()), 'r3': rank3(A), 'has29': has29(A)}
    for side in ('row', 'col'):
        cnt = {}
        for S, s in small_words(A, side):
            c = wclass(A, side, S, s); cnt[c] = cnt.get(c, 0) + 1
        rec['words_' + side] = cnt
    rec['known'] = [c for c, B in kn if inv(B) == inv(A) and same(A, B)]
    out.append(rec)
json.dump(out, open(sys.argv[2], 'w'), indent=0)
print('distinct lines', n, 'classes', len(classes))
for r in out: print(r['r3'], r['has29'], r['words_row'], r['words_col'], 'known', r['known'])
