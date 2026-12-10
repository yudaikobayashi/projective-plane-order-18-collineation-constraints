"""Row skeletons: for a row a of K, all placements of the big cells (K_aj >= 2) as disjoint subsets of Z_p^*
whose internal differences cover Z_p^* exactly once (R1; Lemma B of o19cells: 1-point cells play no role in R1).
Canonical up to multipliers u in Z_p^* (lex-min image).  Used to cut the full CNF into cubes.

usage: python -I skel.py KFILE IDX P ROW   -> prints count (labelled), canonical count
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen2 import read_Ks


def row_skeletons(Krow, p):
    cells = sorted([(k, j) for j, k in enumerate(Krow) if k >= 2], key=lambda c: -c[0])
    assert sum(k * (k - 1) for k, _ in cells) == p - 1, (Krow, p)
    out = []
    used = [False] * p
    used[0] = True
    dused = [False] * p

    def place(ci, cur, start, acc):
        if ci == len(cells):
            out.append(tuple(acc))
            return
        k, j = cells[ci]
        if len(cur) == k:
            place(ci + 1, [], 1, acc + [(j, tuple(cur))])
            return
        for x in range(start, p):
            if used[x]:
                continue
            ds = []
            ok = True
            for y in cur:
                for d in ((x - y) % p, (y - x) % p):
                    if dused[d] or d in ds:
                        ok = False
                        break
                    ds.append(d)
                if not ok:
                    break
            if not ok:
                continue
            used[x] = True
            for d in ds:
                dused[d] = True
            place(ci, cur + [x], x + 1, acc)
            used[x] = False
            for d in ds:
                dused[d] = False
    place(0, [], 1, [])
    return out


def canon(sk, p):
    best = None
    for u in range(1, p):
        im = tuple(sorted((j, tuple(sorted((u * x) % p for x in S))) for j, S in sk))
        if best is None or im < best:
            best = im
    return best


def canonical_row_skeletons(Krow, p):
    seen = set()
    res = []
    for sk in row_skeletons(Krow, p):
        c = canon(sk, p)
        if c not in seen:
            seen.add(c)
            res.append(c)
    return res


if __name__ == '__main__':
    fn, idx, p, row = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    K = read_Ks(fn)[idx]
    sks = row_skeletons(K[row], p)
    can = canonical_row_skeletons(K[row], p)
    print('row', row, K[row], 'labelled', len(sks), 'canonical', len(can))
