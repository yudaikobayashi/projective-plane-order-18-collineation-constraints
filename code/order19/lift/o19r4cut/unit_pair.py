"""soundness unit test of add_pair/add_ord: build random full (row12,row13) assignments that satisfy R2(12,13)
(from a pairing + random column assignment, cols 0..3 sorted), and check every clause added by add_pair/add_ord is
satisfied with z_t = [t = that pairing].  Also an R2 check of the constructed rows independent of pairings()."""
import sys, os, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from run import *
K = read_Ks(KF)[0]; LA = skeletons(K[RA], p, True); LB = skeletons(K[RB], p, False)
rnd = random.Random(7); tested = 0
for c in open('panel_surv.txt').read().strip().split(','):
    i, k = map(int, c.split(':'))
    prs = pairings(LA[i], LB[k])
    if not prs: continue
    F, P = build_cube(K, p, RA, LA[i], RB, LB[k], None)
    n0 = len(F.cl); add_ord(F, P); zs = add_pair(F, P, prs); new = F.cl[n0:]
    for trial in range(20):
        t = rnd.randrange(len(prs)); y4, x5, phi = prs[t]
        cols = list(SHARED); rnd.shuffle(cols)
        pairs = list(phi)
        # sort so that the pairs in cols 0..3 have increasing x
        a03 = sorted([pr for pr, cc in zip(pairs, cols) if cc in (0, 1, 2, 3)])
        asg = {cc: pr for pr, cc in zip(pairs, cols) if cc not in (0, 1, 2, 3)}
        for cc, pr in zip((0, 1, 2, 3), a03): asg[cc] = pr
        f12 = {}; f13 = {}
        for j, xs in LA[i]:
            for x in xs: f12[x] = j
        for j, xs in LB[k]:
            for x in xs: f13[x] = j
        f12[x5] = 5; f13[y4] = 4
        for cc, (x, y) in asg.items(): f12[x] = cc; f13[y] = cc
        # independent R2 check
        diffs = [(y - x) % p for x in f12 for y in f13 if f12[x] == f13[y]]
        assert sorted(diffs) == list(range(1, p)), 'R2 fails'
        assert all(f12[x] != f13[x] for x in range(1, p))
        val = {}
        for (x, a, j), v in P.items():
            if a == 12: val[v] = f12[x] == j
            elif a == 13: val[v] = f13[x] == j
        for u, z in enumerate(zs): val[z] = (u == t)
        for cl in new:
            if all(abs(l) in val for l in cl):
                assert any(val[abs(l)] == (l > 0) for l in cl), ('violated', cl)
        tested += 1
print('random R2-valid 2-row assignments tested:', tested, 'all clauses of ord+pair satisfied')
