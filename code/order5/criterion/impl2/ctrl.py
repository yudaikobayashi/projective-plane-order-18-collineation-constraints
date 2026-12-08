import numpy as np, sys
sys.setrecursionlimit(10000)
from bv import run
for seed in (11,12,13):
    rng=np.random.default_rng(seed)
    F=np.array([rng.permutation([0]*9+[1]*9+[2]*9) for _ in range(13)]).T  # 27x13
    Y=np.zeros((27,39),dtype=int)
    for e in range(27):
        for L in range(13): Y[e,3*L+F[e,L]]=1
    A=Y@Y.T
    r,c,P,mc0=run('ctrl%d'%seed,A.tolist(),f4=False)
    truth=set()
    for L in range(13):
        sets=sorted(sum(1<<e for e in range(27) if F[e,L]==s) for s in range(3))
        truth.add(tuple(sets))
    got=set(tuple(sorted(P[i])) for i in mc0)
    print(' clique==columns of F:',got==truth, len(mc0))
# extra: other side's data for s20 consistency
o=np.load('../impl1/s20_B_t.npy'); m=np.load('s20_B_mine.npy')
I=np.eye(27,dtype=int);J=np.ones((27,27),dtype=int)
for X in (o,m):
    print(sorted(np.round(np.linalg.eigvalsh(X.T@X),6))[:4], round(np.linalg.det(18*I+5*J-X.T@X)))
