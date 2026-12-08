# c15Q layer 2 as linear algebra + layer 3 brute force (replaces c15K/lift.py's full 3^free enumeration).
# Layer 2 (c15K §5, proved): per side, rank(S|K0) <= rho, S = A^T B1 - B1^T A (A = Bbar, B1; dual side A = Bbar^T, B1 -> -B1^T).
#   gauge: B1 = 0 on a spanning forest of H (blocks with Bbar != 0 mod 3); free vars = other nonzero blocks; {2,1} blocks need B1 in {1,2}.
#   sides with rho = 0 give linear equations; solutions enumerated; sides with rho > 0 checked by batch rank.
# Layer 3: each {2,1} block has 3 arrangements per B1 value; check delta <= 5 both sides, r <= 13 (+ disc 1 at 13) both sides, PSD.
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys, itertools, time, numpy as np
sys.path.insert(0,'../c15K')
from lib import rank3, null3, form_rank_disc, U9, U27
from lift import TYPES, arrangements, b1 as b1of, build, rank_batch
from l2lin import side_data
P1=np.eye(27)-1/27
def solve_lin(E, nv):
    """all solutions of E x = 0 over F3 (E: m x nv) -> (basis of nullspace as rows)"""
    if len(E)==0: return np.eye(nv,dtype=np.int64)
    K=null3(np.array(E)%3); return K.T.astype(np.int64)
def analyse(ty, verbose=True, max_l3=None, l2only=False, sampleX=None, seed=0):
    t0=time.time()
    Bb=np.array([[2*TYPES[t][0]+TYPES[t][1] for t in r] for r in ty]); B3=Bb%3
    blocks=[(i,j) for i in range(9) for j in range(9) if ty[i,j]]
    par=list(range(18))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    forest=set()
    for (i,j) in blocks:
        if B3[i,j]:
            a,b=find(i),find(9+j)
            if a!=b: par[a]=b; forest.add((i,j))
    free=[(i,j) for (i,j) in blocks if (i,j) not in forest]
    nv=len(free); n21=[v for v,(i,j) in enumerate(free) if B3[i,j]==0]
    # per side: K0 basis and the linear map x -> K^T S(x) K
    lin=[]; checks=[]
    for side in (0,1):
        A=Bb%3 if side==0 else (Bb.T)%3
        m3,e,K,rho=side_data(A)
        if rho<0: return dict(dead='rho<0')
        d=K.shape[1]
        if d==0: continue
        Cv=np.zeros((nv,d,d),np.int64)
        for v,(i,j) in enumerate(free):
            E=np.zeros((9,9),np.int64); E[i,j]=1
            B1=E if side==0 else (-E.T)%3
            Cv[v]=(K.T@((A.T@B1-B1.T@A)%3)@K)%3
        if rho==0:
            for a in range(d):
                for b in range(a+1,d): lin.append(list(Cv[:,a,b]))
        else: checks.append((Cv,rho))
    N=solve_lin(lin,nv)            # rows: nullspace basis
    dim=len(N)
    # stream the solution space in batches (3^dim can be 4e7)
    nL2pts=0; keepX=[]
    lo=min(dim,9); hi=dim-lo
    low=np.array(list(itertools.product(range(3),repeat=lo)),np.int64) if lo else np.zeros((1,0),np.int64)
    for hc in (itertools.product(range(3),repeat=hi) if hi else [()]):
        if dim:
            coef=np.concatenate([np.repeat(np.array(hc,np.int64)[None],len(low),0),low],1) if hi else low
            X=(coef@N)%3
        else: X=np.zeros((1,nv),np.int64)
        if n21: X=X[(X[:,n21]!=0).all(1)]
        nL2pts+=len(X)
        for Cv,rho in checks:
            if not len(X): break
            Sk=np.einsum('bv,vij->bij',X,Cv)%3
            X=X[rank_batch(Sk)<=rho]
        if len(X): keepX.append(X)
    X=np.concatenate(keepX) if keepX else np.zeros((0,nv),np.int64)
    nL2=len(X)
    if sampleX and len(X)>sampleX: X=X[np.random.default_rng(seed).choice(len(X),sampleX,replace=False)]
    if l2only: return dict(nfree=nv,n21=len(n21),sol_dim=dim,L2pts=nL2pts,L2=nL2,L3nodes=nL2*3**len(n21)),[]
    # layer 3
    opts={}
    for (i,j) in blocks:
        g={}
        for c in arrangements(ty[i,j]): g.setdefault(b1of(c),[]).append(c)
        opts[(i,j)]=g
    res=dict(nfree=nv,n21=len(n21),sol_dim=dim,L2pts=nL2pts,L2=nL2,L3nodes=0,local=0,L3=0,psd=0)
    keep=[]
    fixed=np.zeros((9,9,3),np.int16)
    for (i,j) in forest: fixed[i,j]=opts[(i,j)][0][0]
    vfree=[v for v in range(nv) if v not in n21]
    def cs_batches():
        buf=[]
        for x in X:
            base=fixed.copy()
            for v in vfree:
                i,j=free[v]; base[i,j]=opts[(i,j)][int(x[v])][0]
            lists=[opts[free[v]][int(x[v])] for v in n21]
            for combo in itertools.product(*lists):
                c=base.copy()
                for k,v in enumerate(n21):
                    i,j=free[v]; c[i,j]=combo[k]
                buf.append(c)
                if len(buf)==4096: yield np.array(buf); buf=[]
        if buf: yield np.array(buf)
    for Cs in cs_batches():
        if True:
            B=build(Cs).astype(np.int32); b=len(B); res['L3nodes']+=b
            G1=B.transpose(0,2,1)@B; G2=B@B.transpose(0,2,1)
            off=lambda G: (G-np.eye(27,dtype=np.int32)[None]*G).reshape(b,-1).max(1)
            ok=(off(G1)<=5)&(off(G2)<=5); res['local']+=int(ok.sum()); B=B[ok]
            if not len(B): continue
            r1=rank_batch((B@U27).transpose(0,2,1)@(B@U27)); r2=rank_batch((B.transpose(0,2,1)@U27).transpose(0,2,1)@(B.transpose(0,2,1)@U27))
            for q in np.nonzero((r1<=13)&(r2<=13))[0]:
                good=True
                for M in (B[q],B[q].T):
                    r,dd=form_rank_disc(U27.T@M.T@M@U27)
                    if r==13 and dd!=1: good=False
                if not good: continue
                res['L3']+=1
                if np.linalg.eigvalsh(P1@B[q].T@B[q]@P1)[-1]<=18+1e-9: res['psd']+=1; keep.append(B[q].copy())
    res['time']=round(time.time()-t0,1)
    return res,keep
if __name__=="__main__":
    S=np.load(sys.argv[1]); out=[]
    for k,ty in enumerate(S):
        r=analyse(ty)
        if isinstance(r,dict): print(k,r,flush=True); continue
        res,keep=r; out+=keep; print(k,res,flush=True)
    np.save(sys.argv[1].replace('.npy','_lift2.npy'),np.array(out) if out else np.zeros((0,27,27)))
