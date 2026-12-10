"""column-free exact 3-row test (rows 12,13,14 of r4#0), NOTES sec5.  For a level-2 cube (i,k) and a (12,13) pairing
t = (y4,x5,phi), count (W,V,w4,w5,pair at col 10, matching of the other 9 pairs to row-14 labels) with
R2(12,14), R2(13,14) exact and column injectivity.  Each solution of the plane gives one [proved]."""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
for d in ():
    sys.path.insert(0, os.path.join(HERE, d))
from run import read_Ks, KF, skeletons, pairings, p
K = read_Ks(KF)[0]
LA = skeletons(K[12], p, True); LB = skeletons(K[13], p, False); LC = skeletons(K[14], p, False)
Z = frozenset(range(1, p))
SK14 = [(frozenset(dict(sk)[10]), frozenset(dict(sk)[11])) for sk in LC]

def count3(i, k, pr, first=False):
    return count3_raw(frozenset(dict(LA[i])[4]), frozenset(dict(LB[k])[5]), pr, first)


def count3_raw(A4, B4, pr, first=False, pairs4=None, only=None):
    y4, x5, phi = pr
    tot = 0
    for (W, V) in SK14:
        lab = Z - W - V                                   # row-14 one-cell labels (11)
        for (x10, y10) in phi:
            if x10 in W or y10 in W: continue
            if only is not None and (x10, y10) != only: continue
            D1 = frozenset((w - x10) % p for w in W); D2 = frozenset((w - y10) % p for w in W)
            rest = [pq for pq in phi if pq[0] != x10]
            if pairs4 is not None and ((x10, y10) in pairs4 or len(pairs4) >= 3): continue
            for w4 in lab:
                if w4 in A4 or w4 == y4: continue
                e1 = frozenset((w4 - a) % p for a in A4); e2 = (w4 - y4) % p
                if len(e1) < 4 or e1 & D1 or e2 in D2: continue
                for w5 in lab:
                    if w5 == w4 or w5 in B4 or w5 == x5: continue
                    f1 = (w5 - x5) % p; f2 = frozenset((w5 - b) % p for b in B4)
                    if f1 in D1 or f1 in e1 or len(f2) < 4 or f2 & D2 or e2 in f2: continue
                    L1 = D1 | e1 | {f1}; L2 = D2 | f2 | {e2}
                    if len(L1) != 9 or len(L2) != 9: continue
                    labs = lab - {w4, w5}
                    def rec(t, used, l1, l2):
                        if t == 9: return 1
                        x, y = rest[t]; s = 0
                        for w in labs:
                            if w in used or w == x or w == y: continue
                            a, b = (w - x) % p, (w - y) % p
                            if a in l1 or b in l2: continue
                            s += rec(t + 1, used | {w}, l1 | {a}, l2 | {b})
                            if first and s: return s
                        return s
                    r = rec(0, frozenset(), L1, L2)
                    tot += r
                    if r and pairs4 is not None: pairs4.add((x10, y10))
                    if first and tot: return tot
    return tot

if __name__ == '__main__':
    for c in sys.argv[1].split(','):
        i, k = map(int, c.split(':')); t0 = time.time()
        prs = pairings(LA[i], LB[k])
        res = []
        for pr in prs:
            s4 = set(); count3_raw(frozenset(dict(LA[i])[4]), frozenset(dict(LB[k])[5]), pr, False, s4); res.append(len(s4))
        print(c, 'pairings', len(prs), 'alive3', sum(1 for r in res if r), 'alive(>=3 distinct 4-col pairs)', sum(1 for r in res if r >= 3), 'hist', {v: res.count(v) for v in set(res)}, round(time.time() - t0, 1), flush=True)
