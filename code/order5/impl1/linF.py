"""Angle 3 side test: affine-linear F-codes = [13,3] ternary codes <-> multisets M of 13 points of PG(2,3) (columns).
Word weight for line l: 13 - |l cap M|.  Need d>=8 (|l cap M|<=5), >=14 partners at distance 8 (>=7 lines with 5 points),
and the delta-profile {2x(5-|l cap M|)} must be a merge of {4,4,2^8,1,1} into parts <=5 (delta=0 entries are unmerged slots).
Balanced columns: automatic for a linear code with no zero column."""
import itertools, sys
sys.path.insert(0, '../o5sigma')
from common import INC
from collections import Counter
def merges(parts):
    # all multisets obtainable by merging the multiset parts into groups with sum <= 5
    res = set()
    parts = sorted(parts, reverse=True)
    def rec(i, groups):
        if i == len(parts): res.add(tuple(sorted(groups))); return
        x = parts[i]
        for g in range(len(groups)):
            if groups[g] + x <= 5:
                groups[g] += x; rec(i + 1, groups); groups[g] -= x
        groups.append(x); rec(i + 1, groups); groups.pop()
    rec(0, [])
    return res
if __name__ == '__main__':
    OK = merges([4, 4, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1])
    cnt = 0; good = []
    for M in itertools.combinations_with_replacement(range(13), 13):
        c = Counter(M)
        lc = [sum(c[P] for P in range(13) if INC[L][P]) for L in range(13)]
        if max(lc) > 5 or sum(1 for x in lc if x == 5) < 7: continue
        cnt += 1
        prof = tuple(sorted(d for x in lc for d in (5 - x, 5 - x) if d > 0))
        if prof in OK: good.append((M, sorted(lc)))
    print('multisets with d>=8 and >=7 five-lines:', cnt, ' with B-compatible profile:', len(good))
    for g in good[:10]: print(g)
