# c15QV common definitions (independent of c15Q code)
import prio
import itertools, numpy as np
# cell types: code -> (T = #2s, O = #1s); value Bbar = 2T+O
TYPES = [(0,0),(0,1),(1,0),(0,2),(1,1),(2,0),(1,2)]   # {}, {1}, {2}, {1,1}, {2,1}, {2,2}, {2,1,1}
VAL = [2*t+o for t,o in TYPES]
def all_rows():
    rows = []
    for r in itertools.product(range(7), repeat=9):
        if sum(TYPES[c][0] for c in r)==2 and sum(TYPES[c][1] for c in r)==2:
            rows.append(r)
    return rows
# C = compositions of 3 into 3 parts
CC = [c for c in itertools.product(range(4),repeat=3) if sum(c)==3]
CC.sort(reverse=True)
C4 = np.array([sum((list(x) for x in t), []) for t in itertools.product(CC, repeat=4)], dtype=np.int64)  # 10^4 x 12
C4norm = (C4*C4).sum(1)

import os
_here = os.path.dirname(os.path.abspath(__file__))
def rows_np():
    f = os.path.join(_here, 'rows.npy')
    if not os.path.exists(f):
        np.save(f, np.array(all_rows(), dtype=np.int8))
    return np.load(f).astype(np.int64)
VALA = np.array(VAL); TA = np.array([t for t,o in TYPES]); OA = np.array([o for t,o in TYPES])

# lex-leader extension of d-side labels b'.
# state of one assignment: last (12,), tie flags tw (8,) within-block pairs, tb (3,) block pairs, sums (12,)
WPAIRS = [(3*k+c, 3*k+c+1) for k in range(4) for c in range(2)]
def extend_labels(P, TW, TB, S, prev_bbar_rows, new_bbar_row):
    """P: (m,k,12) assignments, TW (m,8) bool, TB (m,3) bool, S (m,12).
    returns children arrays."""
    m, k, _ = P.shape
    q = int((new_bbar_row**2).sum())
    cand = C4[C4norm == 32 - q]
    if len(cand) == 0: return None
    tgt = 14 - prev_bbar_rows @ new_bbar_row if k else np.zeros(0, dtype=np.int64)
    outP, outTW, outTB, outS = [], [], [], []
    for a in range(m):
        ok = np.ones(len(cand), bool)
        if k:
            ok &= ((cand @ P[a].T) == tgt).all(1)
        ok &= ((S[a] + cand) <= 9).all(1)
        c = cand[ok]
        if len(c) == 0: continue
        tw = np.zeros((len(c), 8), bool)
        good = np.ones(len(c), bool)
        for p,(x,y) in enumerate(WPAIRS):
            if TW[a,p]:
                good &= c[:,x] >= c[:,y]
                tw[:,p] = c[:,x] == c[:,y]
        tb = np.zeros((len(c), 3), bool)
        for p in range(3):
            if TB[a,p]:
                A = c[:,3*p:3*p+3]; Bq = c[:,3*p+3:3*p+6]
                # lex compare triples
                gt = np.zeros(len(c), bool); eq = np.ones(len(c), bool)
                for z in range(3):
                    gt |= eq & (A[:,z] > Bq[:,z]); eq &= A[:,z] == Bq[:,z]
                good &= gt | eq
                tb[:,p] = eq
        c = c[good]; tw = tw[good]; tb = tb[good]
        if len(c) == 0: continue
        outP.append(np.concatenate([np.repeat(P[a][None], len(c), 0), c[:,None,:]], 1))
        outTW.append(tw); outTB.append(tb); outS.append(S[a] + c)
    if not outP: return None
    return np.concatenate(outP), np.concatenate(outTW), np.concatenate(outTB), np.concatenate(outS)
def root_labels():
    return np.zeros((1,0,12),np.int64), np.ones((1,8),bool), np.ones((1,3),bool), np.zeros((1,12),np.int64)
