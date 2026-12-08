import sys, numpy as np
from bv import run
sys.setrecursionlimit(10000)
I=np.eye(27,dtype=int); J=np.ones((27,27),dtype=int)
for i in [int(x) for x in sys.argv[1:]]:
    B=np.load('../data/B_cls%d.npy'%i)
    assert all(sorted(r)[-4:]==[1,1,2,2] for r in B) and all(sorted(c)[-4:]==[1,1,2,2] for c in B.T)
    for side,G in (('t',B.T@B),('d',B@B.T)):
        A=18*I+5*J-G; assert (A.sum(1)==117).all() and (np.diag(A)==13).all()
        run('cls%d%s'%(i,side),A.tolist())
