"""Pattern scan for X: [4,3] rows A,B and rows r1 (3 in B's 4-column), r2 (3 in A's 4-column), in K or K^T. Counts classes and 4-row configs."""
import sys, os, itertools, collections, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import _prio; _prio.below_normal()
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'o19sub'))
from classify import canon, key
T = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
FILES = {'r5': 'o19rK5/K_r5_open.txt', 'r6': 'o19rK6/K_r6_open.txt', 'r7p': 'o19rK6/t7/K_r7_partial.txt'}
def load(f): return [[list(map(int, r)) for r in l.split()[-1].split(',')] for l in open(os.path.join(T, f)) if l.strip()]
def typ(r): return tuple(sorted([v for v in r if v > 1], reverse=True))
def scan(Ks, mode):
    occ = collections.defaultdict(set); pairtypes = collections.Counter()
    for i, K in enumerate(Ks):
        for M in (K, [list(x) for x in zip(*K)]):
            r43 = [a for a in range(17) if typ(M[a]) == (4, 3)]
            for A, B in itertools.permutations(r43, 2):
                a4 = M[A].index(4); b4 = M[B].index(4); a3 = M[A].index(3); b3 = M[B].index(3)
                for r1 in range(17):
                    if r1 in (A, B) or M[r1][b4] != 3: continue
                    for r2 in range(17):
                        if r2 in (A, B, r1) or M[r2][a4] != 3: continue
                        if mode == 'X1' and not (M[r1][a3] == 3 and M[r2][b3] == 3): continue
                        occ[key(canon([M[r] for r in (r1, r2, A, B)]))].add(i)
    return occ
if __name__ == '__main__':
    mode = sys.argv[1]
    Q = open(os.path.join(T, 'o19scout', 'Qkey.txt')).read().strip()
    res = {}
    for tag, f in FILES.items():
        Ks = load(f); occ = scan(Ks, mode)
        cls = set().union(*occ.values()) if occ else set()
        print(tag, len(Ks), 'classes', len(cls), 'configs', len(occ), 'Q-classes', len(occ.get(Q, ())), flush=True)
        res[tag] = {k: sorted(v) for k, v in sorted(occ.items(), key=lambda kv: -len(kv[1]))}
        for k, v in list(res[tag].items())[:12]: print('  ', len(v), k)
    json.dump(res, open(f'scan_{mode}.json', 'w'))
