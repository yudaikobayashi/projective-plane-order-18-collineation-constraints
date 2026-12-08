# apply the same reduction to s1cyc #20 (brank's remaining Z9-invariant S1, r = 10), both sides
import sys, json, numpy as np

def mkB(ps):  # Z9-invariant single-cycle B from the parameters [[a0,b0],[a1,b1],[a2,b2]]
    N = 27; B = np.zeros((N, N), int)
    for i, p in enumerate(ps):
        for k in range(9):
            X = i + 3*k; B[X, X] += 1; B[X, (X+1) % N] += 1; B[X, (p[0]+3*k) % N] += 2; B[X, (p[1]+3*k) % N] += 2
    return B

import cand, clique
good = json.load(open('../data/z9good.json')); B = np.array(mkB(good[20]))
for side, BB in (('t', B), ('d', B.T)):
    np.save(f's20_B_{side}.npy', BB)  # store B (side-oriented) for reproducibility
    A = cand.Amat(BB); masks, _, nf = cand.candidates(A)
    print('s20' + side, 'cand', len(masks), flush=True)
