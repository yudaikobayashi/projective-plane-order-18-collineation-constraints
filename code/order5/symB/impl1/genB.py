# enumerate Gamma-invariant B (orbits 9,9,9 both sides) with delta<=5 both sides and A PSD.
import sys,time,json; import numpy as np; from lib import *
nm=sys.argv[1]; t0=time.time()
ADD,AUT,GEN,chi=group(nm); W=words(ADD,chi); N=len(W)
P3=3**np.arange(27,dtype=np.int64)
key=W.astype(np.int64)@P3; order=np.argsort(key); skey=key[order]
def index_of(Wn):
    k=Wn.astype(np.int64)@P3; pos=np.searchsorted(skey,k); 
    pos=np.minimum(pos,N-1); good=skey[pos]==k
    out=np.full(len(k),-1); out[good]=order[pos[good]]; return out
def apply(perm):  # new[perm[c]] = old[c]
    Wn=np.zeros_like(W); Wn[:,perm]=W; return Wn
# generators of G0 on single words
gens=[]
for j in range(3):
    for g in GEN:
        p=np.arange(27); p[j*9:(j+1)*9]=j*9+ADD[np.arange(9),g]; gens.append(p)
for a in AUT:
    gens.append(np.array([j*9+a[h] for j in range(3) for h in range(9)]))
for bp in [(1,0,2),(1,2,0)]:
    gens.append(np.array([bp[j]*9+h for j in range(3) for h in range(9)]))
# union-find
par=np.arange(N)
def find(x):
    while par[x]!=x: par[x]=par[par[x]]; x=par[x]
    return x
for p in gens:
    img=index_of(apply(p)); assert (img>=0).all()
    for a,b in zip(range(N),img):
        ra,rb=find(a),find(b)
        if ra!=rb: par[max(ra,rb)]=min(ra,rb)
oid=np.array([find(x) for x in range(N)])
reps=np.unique(oid)
# diagonal translation classes
dg=[np.array([j*9+ADD[h][t] for j in range(3) for h in range(9)]) for t in range(9)]
timg=np.stack([index_of(apply(p)) for p in dg],1)
cls_rep=timg.min(1)==np.arange(N)
print(nm,'words',N,'G0-orbits',len(reps),'transl classes',cls_rep.sum(),round(time.time()-t0,1),flush=True)
Wi=W.astype(np.int32); W3=Wi.reshape(N,3,9)
# column signature C[j,j',t] = sum_x w_j(x) w_j'(x+t)
C=np.zeros((N,3,3,9),np.int32)
for t in range(9):
    sh=W3[:,:,ADD[np.arange(9),t]]  # sh[n,j',x] = w_j'(x+t)
    C[:,:,:,t]=np.einsum('njx,nkx->njk',W3,sh)
mask=np.ones((3,3,9),bool); 
for j in range(3): mask[j,j,0]=False
C=C.reshape(N,81); mask=mask.reshape(81)
n2=(W3==2).sum(2); n1=(W3==1).sum(2); typ=n2*3+n1  # N x 3
tkey=typ[:,0]*25+typ[:,1]*5+typ[:,2]
def shiftmat(u):  # M[c,t] = u[(j, x+t)]
    return np.stack([u[dg[t]] if False else u[np.array([j*9+ADD[x][t] for j in range(3) for x in range(9)])] for t in range(9)],1)
SH=[np.array([j*9+ADD[x][t] for j in range(3) for x in range(9)]) for t in range(9)]
def shm(u): return np.stack([u[SH[t]] for t in range(9)],1)
Fhat=np.einsum('njh,kh->njk',W3.astype(float),chi)  # N x 3 x 9chars
results=[]; nb1=0; nb2=0
for r0 in reps:
    a0=r0  # representative word index (min of orbit)
    c0=((Wi@shm(Wi[a0]))<=5).all(1)
    tA=typ[a0]
    cand1=np.nonzero(cls_rep & (oid>=oid[a0]) & c0 & ((n2+n2[a0])<=2).all(1) & ((n1+n1[a0])<=2).all(1) & (C+C[a0]<=5)[:,mask].all(1))[0]
    for a1 in cand1:
        # partial PSD 2 rows
        Bh=np.stack([Fhat[a0],Fhat[a1]])  # 2x3x9
        bad=False
        for k in range(1,9):
            M=Bh[:,:,k]; 
            if np.linalg.eigvalsh(M@M.conj().T).max()>18+1e-9: bad=True;break
        if bad: continue
        S=np.real(Bh[:,:,0]); 
        if np.linalg.eigvalsh(S@S.T-6*np.ones((2,2))).max()>18+1e-9: continue
        nb1+=1
        need2=2-n2[a0]-n2[a1]; need1=2-n1[a0]-n1[a1]
        if (need2<0).any() or (need1<0).any(): continue
        tk=(need2*3+need1); tk=tk[0]*25+tk[1]*5+tk[2]
        cs=C[a0]+C[a1]
        c2=np.nonzero((tkey==tk) & cls_rep & (oid>=oid[a1]) & c0)[0]
        if len(c2)==0: continue
        c2=c2[((Wi[c2]@shm(Wi[a1]))<=5).all(1)]
        c2=c2[(C[c2]+cs<=5)[:,mask].all(1)]
        for a2 in c2:
            Bh3=np.stack([Fhat[a0],Fhat[a1],Fhat[a2]])
            ok=True
            for k in range(1,9):
                M=Bh3[:,:,k]
                if np.linalg.svd(M,compute_uv=False)[0]**2>18+1e-9: ok=False;break
            if not ok: continue
            S=np.real(Bh3[:,:,0]); sv=np.linalg.svd(S,compute_uv=False)
            if sv[1]**2>18+1e-9: continue
            nb2+=1; results.append((int(a0),int(a1),int(a2)))
print(nm,'pairs',nb1,'B (delta,PSD)',nb2,round(time.time()-t0,1),flush=True)
np.save(f'W_{nm}.npy',W); json.dump(results,open(f'B_{nm}.json','w'))
