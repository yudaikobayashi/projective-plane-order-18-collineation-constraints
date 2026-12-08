# Levels 2-3: lift a level-1 content matrix (block types) to all t-invariant B up to the rotation gauge, and test
# local delta<=5 (both sides), level-2 (m2 even, 3m3+2m2<=13), level-3 (r<=13, r=13 => disc 1), PSD.
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys, itertools, numpy as np
from lib import U27, NU, form_rank_disc, rank3
TYPES=[(0,0),(0,1),(0,2),(1,0),(1,1),(1,2),(2,0)]       # (number of 2s, number of 1s) = sorted(E2) order in bfs*.py
def arrangements(t):
    n2,n1=TYPES[t]; out=set()
    for pos in itertools.permutations(range(3),n2+n1):
        c=[0,0,0]
        for k,p in enumerate(pos): c[p]=2 if k<n2 else 1
        out.add(tuple(c))
    return sorted(out)
def b1(c): return (c[1]+2*c[2])%3
def rank_batch(A):
    """ranks mod 3 of a batch (b,n,m)"""
    A=(A%3).astype(np.int8); b,n,m=A.shape; r=np.zeros(b,int); ar=np.arange(b); rows=np.arange(n)
    for c in range(m):
        mask=(A[:,:,c]!=0)&(rows[None,:]>=r[:,None]); has=mask.any(1)
        if not has.any(): continue
        piv=mask.argmax(1); sel=ar[has]; p=piv[has]; rr=r[has]
        tmp=A[sel,rr].copy(); A[sel,rr]=A[sel,p]; A[sel,p]=tmp
        pr=A[sel,rr]; pr=(pr*pr[:,c:c+1])%3            # normalise (inverse of 1 is 1, of 2 is 2)
        A[sel,rr]=pr
        f=A[sel,:,c].copy(); f[np.arange(len(sel)),rr]=0
        A[sel]=(A[sel]-f[:,:,None]*pr[:,None,:])%3
        r[has]+=1
    return r
P1=np.eye(27)-1/27
NU2=NU@NU
def build(Cs):
    """Cs: (b,9,9,3) block first rows -> B (b,27,27); B[(i,a),(j,b)] = c_ij((b-a)%3)"""
    b=len(Cs); B=np.zeros((b,9,3,9,3),np.int16)
    for a in range(3):
        for bb in range(3): B[:,:,a,:,bb]=Cs[:,:,:,(bb-a)%3]
    return B.reshape(b,27,27)
def analyse(TY, limit=3**12, rng=None, verbose=True):
    blocks=[(i,j) for i in range(9) for j in range(9) if TY[i,j]]
    Bbar=np.array([[2*TYPES[t][0]+TYPES[t][1] for t in row] for row in TY])
    # spanning forest of H (Bbar not 0 mod 3)
    par=list(range(18))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    forest=set()
    for (i,j) in blocks:
        if Bbar[i,j]%3:
            a,b=find(i),find(9+j)
            if a!=b: par[a]=b; forest.add((i,j))
    comps=len({find(x) for x in range(18)})
    opts=[]   # per block: list over B1 values of list of arrangements
    for (i,j) in blocks:
        ar=arrangements(TY[i,j]); g={}
        for c in ar: g.setdefault(b1(c),[]).append(c)
        if (i,j) in forest: g={0:g[0]}; assert len(g[0])==1
        opts.append([g[v] for v in sorted(g)])
    n2=int(np.prod([len(o) for o in opts],dtype=float))
    n3=int(np.prod([sum(len(x) for x in o) for o in opts],dtype=float))
    res=dict(level2=n2,level3=n3,components=comps,L2=0,L3nodes=0,local=0,L3=0,psd=0)
    keep=[]
    def blist(ch, sub):
        Cs=np.zeros((len(ch),9,9,3),np.int16)
        for k,(i,j) in enumerate(blocks):
            arr=np.array([opts[k][v][s] for v,s in zip(ch[:,k],sub[:,k])]) if sub is not None else np.array([opts[k][v][0] for v in ch[:,k]])
            Cs[:,i,j,:]=arr
        return build(Cs).astype(np.int32)
    choice=np.array(list(itertools.product(*[range(len(o)) for o in opts])))
    surv=[]
    for s in range(0,len(choice),4096):
        ch=choice[s:s+4096]; B=blist(ch,None); L2=np.ones(len(ch),bool)
        for M in (B, B.transpose(0,2,1)):
            BU=M@U27
            rk1=rank_batch(BU.transpose(0,2,1)@NU@BU); rk2=rank_batch(BU.transpose(0,2,1)@NU2@BU)
            m3=rk2; m2=rk1-2*m3
            L2&=(m3<=4)&(m2%2==0)&(3*m3+2*m2<=13)
        surv+=list(ch[L2])
    res['L2']=len(surv)
    for ch in surv:
        subs=np.array(list(itertools.product(*[range(len(opts[k][v])) for k,v in enumerate(ch)])))
        res['L3nodes']+=len(subs)
        for s in range(0,len(subs),4096):
            sb=subs[s:s+4096]; chh=np.repeat(ch[None],len(sb),0); B=blist(chh,sb); b=len(B)
            G1=B.transpose(0,2,1)@B; G2=B@B.transpose(0,2,1)
            off=lambda G: (G-np.eye(27,dtype=np.int32)[None]*G).reshape(b,-1).max(1)
            ok=(off(G1)<=5)&(off(G2)<=5); res['local']+=int(ok.sum())
            B=B[ok]
            if not len(B): continue
            r1=rank_batch((B@U27).transpose(0,2,1)@(B@U27)); r2=rank_batch((B.transpose(0,2,1)@U27).transpose(0,2,1)@(B.transpose(0,2,1)@U27))
            for q in np.nonzero((r1<=13)&(r2<=13))[0]:
                good=True
                for M in (B[q],B[q].T):
                    r,d=form_rank_disc(U27.T@M.T@M@U27)
                    if r==13 and d!=1: good=False
                if not good: continue
                res['L3']+=1
                if np.linalg.eigvalsh(P1@B[q].T@B[q]@P1)[-1]<=18+1e-9: res['psd']+=1; keep.append(B[q])
    return res,keep
if __name__=="__main__":
    A=np.load(sys.argv[1]); out=[]
    for k,TY in enumerate(A):
        res,keep=analyse(TY)
        print(k,res,flush=True); out+=keep
    np.save(sys.argv[1].replace('.npy','_lift.npy'),np.array(out) if out else np.zeros((0,27,27)))
