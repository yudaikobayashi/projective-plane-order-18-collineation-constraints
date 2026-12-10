import sys, pickle, itertools
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from collections import Counter
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
res = pickle.load(open("blocks.pkl", "rb"))
for ci, (Q, B) in enumerate(res):
    O = [(m, i) for m in range(18) for i in range(g)]; oid = {o: k for k, o in enumerate(O)}
    cell = [(i, Q[m][i]) for (m, i) in O]
    cnt = Counter()
    for blk in B:
        ids = sorted(oid[o] for o in blk)
        for p in itertools.combinations(ids, 2): cnt[p] += 1
    bad = Counter(); tot = Counter()
    for a in range(108):
        for b in range(a+1, 108):
            if O[a][0] == O[b][0]: continue
            ca, cb = cell[a], cell[b]
            base = 3 if ca == cb else (ca[0] == cb[0]) + (ca[1] == cb[1]) + (L[ca[0]][ca[1]] == L[cb[0]][cb[1]])
            need = 3 - base
            tot[(base, cnt[(a, b)] > 0)] += 1
            if need > 0 and cnt[(a, b)] == 0: bad[base] += 1
    print("cover", ci, "Q multiplicities", Counter(Counter(map(tuple, Q)).values()), " pairs needing coverage but in no candidate block:", dict(bad), dict(tot))
