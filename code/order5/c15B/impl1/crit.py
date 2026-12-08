# A^{-1} 13-clique criterion (Proposition o5crit) on the survivors B_reps_lift.npy, both sides,
# with the programs of ../../criterion/impl1 (cand.py: 9-sets, clique.py: partitions, edges, maximal clique).
import os, sys, numpy as np
sys.path.insert(0, os.path.join('..', '..', 'criterion', 'impl1'))
import cand, clique
S = np.load(sys.argv[1] if len(sys.argv) > 1 else 'B_reps_lift.npy')
_load = np.load
for k, B in enumerate(S):
    for side, M in (('t', B), ('d', B.T)):
        M = M.astype(np.int64); A = cand.Amat(M)
        det = round(np.linalg.det(A.astype(float)))
        masks, Ae, nf = cand.candidates(A)
        # clique.run reads ../data/B_cls*.npy and cand_*.npy; hand it this matrix (side already applied) instead
        clique.np.load = lambda p, *a, **kw: masks if p.startswith('cand_') else (M if 'B_cls' in p else _load(p, *a, **kw))
        print(f'survivor {k} side {side}: det A ~ {det:.3e}', end='  ', flush=True)
        clique.run('cls0t')
        clique.np.load = _load
