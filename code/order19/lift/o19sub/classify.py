"""Classify row sub-configurations (k rows of K or K^T, up to row and column permutations) of the 107 open r_K=5 classes."""
import itertools, json, os, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__))
Ks = [[list(map(int, r)) for r in l.split()[-1].split(',')] for l in open(os.path.join(HERE, '..', 'o19rK5', 'K_r5_open.txt'))]
def canon(rows):
    best = None
    for perm in itertools.permutations(rows):
        cols = tuple(sorted(zip(*perm), reverse=True))
        if best is None or cols < best: best = cols
    return best
def key(c): return '|'.join(''.join(map(str, col)) for col in c)
def typ(r): return tuple(sorted([v for v in r if v > 1], reverse=True))
if __name__ == '__main__':
    k = int(sys.argv[1])
    occ = collections.defaultdict(set)
    for i, K in enumerate(Ks):
        for M in (K, [list(x) for x in zip(*K)]):
            for S in itertools.combinations(range(17), k):
                occ[key(canon([M[a] for a in S]))].add(i)
    print('distinct', len(occ))
    ranked = sorted(occ.items(), key=lambda kv: -len(kv[1]))
    json.dump({kk: sorted(v) for kk, v in ranked}, open(os.path.join(HERE, f'sub{k}.json'), 'w'))
    for kk, v in ranked[:15]: print(len(v), kk)
    # greedy cover
    left = set(range(len(Ks))); cov = []
    while left:
        kk, v = max(occ.items(), key=lambda kv: len(kv[1] & left)); cov.append((kk, len(v & left))); left -= v
    print('greedy cover size', len(cov))
