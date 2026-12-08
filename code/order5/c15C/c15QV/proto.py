# Python prototype of the c15QV search (for validation of the C version at small depth)
import sys, time, numpy as np
from common import *
R = rows_np()                       # 1944 x 9 codes
order = np.lexsort(R.T[::-1])[::-1] # descending lex
R = R[order]
RV = VALA[R]; RT = TA[R]; RO = OA[R]
MAXD = int(sys.argv[1]); PSDP = int(sys.argv[2]) if len(sys.argv)>2 else 1
P1 = np.eye(9) - np.ones((9,9))/9
cnt = [0]*10; leaves = []
def dfs(k, start, colT, colO, tie, bb, lab):
    cnt[k] += 1
    if k == MAXD:
        leaves.append(tuple(sel)); return
    idx = np.arange(start, len(R))
    ok = ((colT + RT[idx]) <= 2).all(1) & ((colO + RO[idx]) <= 2).all(1)
    for p in range(8):
        if tie[p]: ok &= R[idx,p] >= R[idx,p+1]
    for r in idx[ok]:
        row = RV[r]
        nb = np.vstack([bb, row]) if k else row[None]
        if PSDP:
            M = P1 @ (nb.T @ nb) @ P1
            if np.linalg.eigvalsh(M)[-1] > 18 + 1e-9: continue
        ch = extend_labels(*lab, bb if k else np.zeros((0,9),np.int64), row)
        if ch is None: continue
        sel.append(r)
        ntie = tie & (R[r,:-1] == R[r,1:])
        dfs(k+1, r, colT + RT[r], colO + RO[r], ntie, nb, ch)
        sel.pop()
sel = []
t = time.time()
dfs(0, 0, np.zeros(9,np.int64), np.zeros(9,np.int64), np.ones(8,bool), np.zeros((0,9),np.int64), root_labels())
print('nodes per depth', cnt[:MAXD+1], 'time %.1f' % (time.time()-t))
