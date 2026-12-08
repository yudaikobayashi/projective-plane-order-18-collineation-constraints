import json, numpy as np, sys
sys.setrecursionlimit(10000)
from bv import run
d=json.load(open('../data/z9good.json'))
def mkB(g):
    B=np.zeros((27,27),dtype=int)
    for i in range(27):
        a,b=g[i%3]; B[i,i]+=1; B[i,(i+1)%27]+=1; B[i,(a+i-i%3)%27]+=2; B[i,(b+i-i%3)%27]+=2
    return B
def rank3(M):
    M=[[x%3 for x in r] for r in M]; r=0; n=len(M); m=len(M[0])
    for c in range(m):
        p=next((i for i in range(r,n) if M[i][c]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; iv=M[r][c]  # 1 or 2, self-inverse mod 3
        M[r]=[(x*iv)%3 for x in M[r]]
        for i in range(n):
            if i!=r and M[i][c]:
                f=M[i][c]; M[i]=[(x-f*y)%3 for x,y in zip(M[i],M[r])]
        r+=1
    return r
I=np.eye(27,dtype=int); J=np.ones((27,27),dtype=int)
def Mrank(G):
    u=(G[0]-1)%3
    M=(G-J-u[:,None]-u[None,:])%3
    return rank3(M.tolist())
ranks=[]
for k,g in enumerate(d):
    B=mkB(g)
    ok=all(sorted(r)[-4:]==[1,1,2,2] and sorted(r)[-5]==0 for r in B) and all(sorted(c)[-4:]==[1,1,2,2] and sorted(c)[-5]==0 for c in B.T)
    dt=max((B.T@B-np.diag(np.diag(B.T@B))).max(),(B@B.T-np.diag(np.diag(B@B.T))).max())
    ranks.append((k,ok,int(dt),Mrank(B.T@B),Mrank(B@B.T)))
print(ranks)
k20=[k for k,ok,dt,r1,r2 in ranks if r1==10]
print('r=10:',k20)
B=mkB(d[k20[0]]); np.save('s20_B_mine.npy',B)
for side,G in (('t',B.T@B),('d',B@B.T)):
    A=18*I+5*J-G; assert (A.sum(1)==117).all()
    run('s20'+side,A.tolist())
