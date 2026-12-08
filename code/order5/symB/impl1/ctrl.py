# positive control for the criterion code used here (bv.run from ../../criterion/impl2): random F with (F1)
import sys,numpy as np; sys.path.insert(0,'../../criterion/impl2'); sys.setrecursionlimit(10000); from bv import run
rng=np.random.default_rng(2026)
F=np.array([rng.permutation([0]*9+[1]*9+[2]*9) for _ in range(13)]).T
Y=np.zeros((27,39),dtype=int)
for e in range(27):
    for L in range(13): Y[e,3*L+F[e,L]]=1
r,c,P,mc0=run('ctrl2026',(Y@Y.T).tolist(),f4=False)
truth={tuple(sorted(sum(1<<e for e in range(27) if F[e,L]==s) for s in range(3))) for L in range(13)}
print('clique size',len(mc0),'== columns of F:',set(tuple(sorted(P[i])) for i in mc0)==truth)
