# collect depth-9 leaves of dfs.c, apply t-side (OQ), m3/e both sides, classes; compare with c15Q final1_surv.npy
import glob, sys, pickle, numpy as np
from common import *
from checks import *
R = np.load('rows_sorted.npy').astype(np.int64)
sets = set()
for f in glob.glob('run/leaves_*.txt'):
    for line in open(f):
        x = list(map(int, line.split()))
        if len(x) == 10: sets.add(tuple(x[:9]))
print('leaves (distinct ordered row sets)', len(sets))
surv = []; stat = {}
for s in sorted(sets):
    C = R[list(s)]; Bb = VALA[C]
    okd, nd = oq_side(Bb)          # d side (rows): re-check from scratch in Python
    okt, nt = oq_side(Bb.T.copy()) # t side (columns)
    m3t, et = m3e(Bb.T @ Bb); m3d, ed = m3e(Bb @ Bb.T)
    key = (okd, okt, 3*m3t+4*et <= 13 and 3*m3d+4*ed <= 13)
    stat[key] = stat.get(key, 0) + 1
    assert lam2(Bb.T @ Bb) <= 18 + 1e-9 and m3t <= 4 and m3d <= 4 or not (okd and okt)
    if all(key): surv.append(C)
print('stats (okd, okt, e-cond):', stat)
cls = classes(surv)
print('survivors', len(surv), 'classes', len(cls))
enc = lambda C: (3*TA[C] + OA[C])     # c15K/c15Q encoding 3T+O
reps = [surv[c[0]] for c in cls]
pickle.dump({'reps_codes': reps, 'classes': cls}, open('final_classes.pkl', 'wb'))
ref = np.load('../c15Q/final1_surv.npy')
# convert ref (3T+O) to my codes
inv = {3*t+o: i for i, (t, o) in enumerate(TYPES)}
refc = [np.vectorize(inv.get)(M) for M in ref]
allm = [np.asarray(m) for m in reps] + refc
cl2 = classes(allm)
n = len(reps); both = sum(1 for c in cl2 if any(i < n for i in c) and any(i >= n for i in c))
onlymine = sum(1 for c in cl2 if all(i < n for i in c)); onlyref = sum(1 for c in cl2 if all(i >= n for i in c))
multi = [c for c in cl2 if sum(i < n for i in c) > 1 or sum(i >= n for i in c) > 1]
print('compare: mine %d classes, ref %d matrices; common %d, only mine %d, only ref %d, merged-within %d' % (n, len(ref), both, onlymine, onlyref, len(multi)))
