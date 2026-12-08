# c15Q: complete level-1 BFS for case C (c15K/bfs4.py) + the orbit-quotient prune (OQ) on the row side (d side, monotone):
#   for the chosen rows S, 18I+15J - Bbar_S Bbar_S^T must be the Gram (minus J) of tuples in C^4, partial label sums <= 9;
#   cheap mod-3 shadow first: rank_F3(Bbar_S Bbar_S^T + J) <= 4.
# At depth 9: OQ complete on both sides (+ stats: (Q1), m3, e).  Levels are saved (resumable per level).
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"; os.environ["OMP_NUM_THREADS"]="1"
import sys, itertools, time, pickle, numpy as np
sys.path.insert(0,'../c15K')
from lift import rank_batch
from lib import form_rank_disc, U9
from oq import solve, pair_ok
case='C'; LAM=18.0; CJ=(36-LAM)/9
USE_OQ=('--no-oq' not in sys.argv); TL=float(os.environ.get('TL','580'))
E2={(0,0):0,(1,0):0,(0,1):0,(2,0):4,(0,2):1,(1,1):2,(1,2):5}
TYP={k:i for i,k in enumerate(sorted(E2))}
rows=[]
for t in itertools.product(range(3),repeat=9):
    if sum(t)!=2: continue
    for o in itertools.product(range(3),repeat=9):
        if sum(o)!=2: continue
        if any((a,b) not in E2 for a,b in zip(t,o)): continue
        d=sum(E2[(a,b)] for a,b in zip(t,o))
        if d>5: continue
        rows.append((t,o))
T=np.array([r[0] for r in rows]); O=np.array([r[1] for r in rows]); BB=2*T+O
EE=np.array([[E2[(a,b)] for a,b in zip(*r)] for r in rows]); TY=np.array([[TYP[(a,b)] for a,b in zip(*r)] for r in rows])
n=len(rows); NR=(BB*BB).sum(1); print(case,"content rows",n,"OQ",USE_OQ,flush=True)
P9=np.eye(9)-1/9
def ok_set(Bq):
    if np.linalg.eigvalsh(P9@Bq.T@Bq@P9)[-1]>LAM+1e-9: return False
    k=len(Bq); return np.linalg.eigvalsh(LAM*np.eye(k)+CJ-Bq@Bq.T)[0]>=-1e-9
t0=time.time()
if os.path.exists('pairC.npy') and USE_OQ: C=np.load('pairC.npy')
else:
    C=np.zeros((n,n),bool)
    for a in range(n):
        m=((T+T[a])<=2).all(1)&((O+O[a])<=2).all(1)&((EE+EE[a])<=5).all(1)
        for b in np.nonzero(m)[0]:
            if b<a: C[a,b]=C[b,a]
            elif ok_set(BB[[a,b]]):
                # OQ on the pair (d side): A1' = 18I+15J-Bbar Bbar^T restricted; norm-1 = 32-|row|^2, ip = 14-<row_a,row_b>
                C[a,b]=(not USE_OQ) or pair_ok(32-int(NR[a]),32-int(NR[b]),14-int(BB[a]@BB[b]))
    if USE_OQ: np.save('pairC.npy',C)
print("pair table",round(time.time()-t0,1),"density",C.mean().round(4),flush=True)
PERMS={k:np.array(list(itertools.permutations(range(k)))) for k in range(1,8)}
def canon(ty):
    k=len(ty); P=PERMS[k]; W=7**np.arange(k)[::-1]
    codes=(ty[P]*W[None,:,None]).sum(1); codes.sort(1)
    return codes[np.lexsort(codes.T[::-1])[0]].tobytes()
def A1d(Bq): return 18*np.eye(len(Bq),dtype=np.int64)+15-Bq@Bq.T
stats={'oq_calls':0,'oq_kill':0,'mod3_kill':0}
start=0; cur=[[]]
for k in range(9):
    if os.path.exists(f'bfs6_lev{k+1}.pkl'): cur=pickle.load(open(f'bfs6_lev{k+1}.pkl','rb')); start=k+1; continue
    if k<start: continue
    CH=int(os.environ.get('CHUNK','400')); nch=(len(cur)+CH-1)//CH
    for ci in range(nch):
      cf=f'bfs6_lev{k+1}_c{ci}.pkl'
      if os.path.exists(cf): continue
      if time.time()-t0>TL: print("TIME LIMIT at level",k+1,"chunk",ci,"/",nch,flush=True); sys.exit(2)
      nxt={}
      for sel in cur[ci*CH:(ci+1)*CH]:
          if sel:
              m=C[sel].all(0)
              ct=T[sel].sum(0); co=O[sel].sum(0); ce=EE[sel].sum(0)
              m&=((T+ct)<=2).all(1)&((O+co)<=2).all(1)&((EE+ce)<=5).all(1)
          else: m=np.ones(n,bool)
          idx=np.nonzero(m)[0]
          if len(idx)==0: continue
          Bp=BB[sel] if sel else np.zeros((0,9),int)
          Ms=(Bp.T@Bp)[None]+BB[idx][:,:,None]*BB[idx][:,None,:]
          idx=idx[np.linalg.eigvalsh(P9[None]@Ms@P9[None])[:,-1]<=LAM+1e-9]
          if len(idx)==0: continue
          if k>=1:
              G=np.zeros((len(idx),k+1,k+1)); G[:,:k,:k]=Bp@Bp.T; cr=BB[idx]@Bp.T; G[:,k,:k]=cr; G[:,:k,k]=cr; G[:,k,k]=(BB[idx]**2).sum(1)
              idx=idx[np.linalg.eigvalsh(LAM*np.eye(k+1)[None]+CJ-G)[:,0]>=-1e-9]
          ctT=T[sel].sum(0) if sel else np.zeros(9,int); ctO=O[sel].sum(0) if sel else np.zeros(9,int)
          best=None
          for j in range(9):
              for need,Mat in ((2-ctT[j],T),(2-ctO[j],O)):
                  if need>0:
                      cnt=int((Mat[idx,j]>0).sum())
                      if best is None or cnt<best[0]: best=(cnt,j,Mat)
          if best[0]==0: continue
          idx=idx[best[2][idx,best[1]]>0]
          if len(idx)==0: continue
          Bq=np.concatenate([np.repeat(Bp[None],len(idx),0),BB[idx][:,None,:]],1); Gq=Bq@Bq.transpose(0,2,1)
          if k+1>=5:
              Uk=np.zeros((k+1,k),int); Uk[np.arange(k),np.arange(k)]=1; Uk[k,:]=-1
              idx2=rank_batch(Uk.T[None]@Gq@Uk[None])<=4; idx=idx[idx2]; Gq=Gq[idx2]
          if USE_OQ and k+1>=3 and len(idx):
              keep=rank_batch(Gq+1)<=4; stats['mod3_kill']+=int((~keep).sum()); idx=idx[keep]
          for c in idx:
              s2=sel+[int(c)]
              key=canon(TY[s2]) if k+1<=7 else tuple(sorted(s2))
              if key in nxt: continue
              if USE_OQ and k+1>=3:
                  stats['oq_calls']+=1
                  if solve(A1d(BB[s2]),complete=False)[0]==0: stats['oq_kill']+=1; nxt[key]=None; continue
              nxt[key]=s2
      pickle.dump({k2:v for k2,v in nxt.items()},open(cf,'wb'))
    merged={}
    for ci in range(nch):
        for k2,v in pickle.load(open(f'bfs6_lev{k+1}_c{ci}.pkl','rb')).items():
            if k2 not in merged or merged[k2] is None: merged[k2]=v if (k2 not in merged) else merged[k2]
            if v is None: merged[k2]=None
    cur=[v for v in merged.values() if v is not None]
    pickle.dump(cur,open(f'bfs6_lev{k+1}.pkl','wb'))
    print("level",k+1,"classes",len(cur),"time",round(time.time()-t0,1),stats,flush=True)
    if not cur: break
fin=[]
for sel in cur:
    if len(sel)<9: continue
    Bb=BB[sel]
    oq=[solve(18*np.eye(9,dtype=np.int64)+15-M)[0]>0 for M in (Bb.T@Bb, Bb@Bb.T)]
    fin.append((TY[sel],form_rank_disc(U9.T@Bb.T@Bb@U9)[0],form_rank_disc(U9.T@Bb@Bb.T@U9)[0],oq))
print("level-9 complete",len(fin),"; m3<=4 both",sum(f[1]<=4 and f[2]<=4 for f in fin),"; OQ both",sum(all(f[3]) for f in fin),
      "; m3+OQ",sum(f[1]<=4 and f[2]<=4 and all(f[3]) for f in fin))
pickle.dump(fin,open('bfs6_final.pkl','wb'))
