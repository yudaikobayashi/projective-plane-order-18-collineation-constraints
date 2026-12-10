import os, json, collections, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
Ks = [[list(map(int, r)) for r in l.split()[-1].split(',')] for l in open(os.path.join(HERE, '..', 'o19rK5', 'K_r5_open.txt'))]
def typ(r): return ''.join(map(str, sorted([v for v in r if v > 1], reverse=True)))
dead = {13, 39, 49, 50, 51, 72}
cnt = collections.Counter()
for i, K in enumerate(Ks):
    T = [collections.Counter(typ(r) for r in M) for M in (K, list(zip(*K)))]
    print(i, 'R', dict(T[0]), 'C', dict(T[1]))
