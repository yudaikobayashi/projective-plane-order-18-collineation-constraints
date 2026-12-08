# Level-1 exhaustive search, faster version of bfs1.py: pairwise-compatibility table + same prunes + exact canonical dedup.
# Content matrix: T (number of 2s), O (number of 1s) of each 3x3 block; Bbar = 2T+O.
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"; os.environ["OMP_NUM_THREADS"]="1"
import sys, itertools, math, time, numpy as np
from lift import rank_batch
from lib import rank3, form_rank_disc, U9
case=sys.argv[1]; LAM=float(sys.argv[2]) if len(sys.argv)>2 else 18.0; CJ=(36-LAM)/9
MAXLEV=int(sys.argv[3]) if len(sys.argv)>3 else 9
E2={(0,0):0,(1,0):0,(0,1):0,(2,0):4,(0,2):1,(1,1):2,(1,2):5}
TYP={k:i for i,k in enumerate(sorted(E2))}
rows=[]
for t in itertools.product(range(3),repeat=9):
    if sum(t)!=2: continue
    for o in itertools.product(range(3),repeat=9):
        if sum(o)!=2: continue
        if any((a,b) not in E2 for a,b in zip(t,o)): continue
        d=sum(E2[(a,b)] for a,b in zip(t,o))
        if d>5 or (case=='B' and d not in (1,2,4)): continue
        rows.append((t,o))
T=np.array([r[0] for r in rows]); O=np.array([r[1] for r in rows]); BB=2*T+O
EE=np.array([[E2[(a,b)] for a,b in zip(*r)] for r in rows]); TY=np.array([[TYP[(a,b)] for a,b in zip(*r)] for r in rows])
n=len(rows); print(case,"LAM",LAM,"content rows",n,flush=True)
P9=np.eye(9)-1/9
def ok_set(Bq):
    if np.linalg.eigvalsh(P9@Bq.T@Bq@P9)[-1]>LAM+1e-9: return False
    k=len(Bq); return np.linalg.eigvalsh(LAM*np.eye(k)+CJ-Bq@Bq.T)[0]>=-1e-9
t0=time.time()
C=np.zeros((n,n),bool)
for a in range(n):
    m=((T+T[a])<=2).all(1)&((O+O[a])<=2).all(1)&((EE+EE[a])<=5).all(1)
    for b in np.nonzero(m)[0]:
        if b<a: C[a,b]=C[b,a]
        else: C[a,b]=ok_set(BB[[a,b]])
print("pair table",round(time.time()-t0,1),"density",C.mean().round(4),flush=True)
PERMS={k:np.array(list(itertools.permutations(range(k)))) for k in range(1,8)}
def canon(ty):
    k=len(ty); P=PERMS[k]; W=7**np.arange(k)[::-1]
    codes=(ty[P]*W[None,:,None]).sum(1); codes.sort(1)
    return codes[np.lexsort(codes.T[::-1])[0]].tobytes()
cur=[[]]
for k in range(MAXLEV):
    nxt={}
    for sel in cur:
        if sel:
            m=C[sel].all(0)
            ct=T[sel].sum(0); co=O[sel].sum(0); ce=EE[sel].sum(0)
            m&=((T+ct)<=2).all(1)&((O+co)<=2).all(1)&((EE+ce)<=5).all(1)
        else: m=np.ones(n,bool); ce=np.zeros(9,int)
        if k==8 and case=='B': m&=np.isin(EE+ce,[1,2,4]).all(1)
        idx=np.nonzero(m)[0]
        if len(idx)==0: continue
        Bp=BB[sel] if sel else np.zeros((0,9),int)
        Ms=(Bp.T@Bp)[None]+BB[idx][:,:,None]*BB[idx][:,None,:]
        idx=idx[np.linalg.eigvalsh(P9[None]@Ms@P9[None])[:,-1]<=LAM+1e-9]
        if len(idx)==0: continue
        if k>=1:
            G=np.zeros((len(idx),k+1,k+1)); G[:,:k,:k]=Bp@Bp.T; cr=BB[idx]@Bp.T; G[:,k,:k]=cr; G[:,:k,k]=cr; G[:,k,k]=(BB[idx]**2).sum(1)
            idx=idx[np.linalg.eigvalsh(LAM*np.eye(k+1)[None]+CJ-G)[:,0]>=-1e-9]
        # branch only on rows that supply the most constrained missing unit (a 2 or a 1 of some column);
        # complete: every completion must contain such a row. Dead if some missing unit has no candidate.
        ctT=T[sel].sum(0) if sel else np.zeros(9,int); ctO=O[sel].sum(0) if sel else np.zeros(9,int)
        best=None
        for j in range(9):
            for need,Mat in ((2-ctT[j],T),(2-ctO[j],O)):
                if need>0:
                    cnt=int((Mat[idx,j]>0).sum())
                    if best is None or cnt<best[0]: best=(cnt,j,Mat)
        if best[0]==0: continue
        idx=idx[best[2][idx,best[1]]>0]
        if k+1>=5 and len(idx):
            # rank of the row-side form B B^T on {x in span(e_S): sum x = 0} is <= m3_d <= 4  (restriction of a form)
            Uk=np.zeros((k+1,k),int); Uk[np.arange(k),np.arange(k)]=1; Uk[k,:]=-1
            Bq=np.concatenate([np.repeat(Bp[None],len(idx),0),BB[idx][:,None,:]],1)
            Gq=Bq@Bq.transpose(0,2,1)
            idx=idx[rank_batch(Uk.T[None]@Gq@Uk[None])<=4]
        for c in idx:
            s2=sel+[int(c)]
            key=canon(TY[s2]) if k+1<=7 else tuple(sorted(s2))
            if key not in nxt: nxt[key]=s2
    cur=list(nxt.values())
    print("level",k+1,"classes",len(cur),"time",round(time.time()-t0,1),flush=True)
    if not cur: break
fin=[]
for sel in cur:
    if len(sel)<9: continue
    Bb=BB[sel]
    fin.append((TY[sel],form_rank_disc(U9.T@Bb.T@Bb@U9)[0],form_rank_disc(U9.T@Bb@Bb.T@U9)[0]))
good=[f[0] for f in fin if f[1]<=4 and f[2]<=4]
print("level-9 PSD-complete (labelled-dedup)",len(fin),"; with m3<=4 both sides",len(good))
np.save(f"bfs4_{case}_{LAM}.npy",np.array(good) if good else np.zeros((0,9,9)))
np.save(f"bfs4all_{case}_{LAM}.npy",np.array([f[0] for f in fin]) if fin else np.zeros((0,9,9)))
