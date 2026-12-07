"""Independent numeric check of lemma cap5 (o19rk NOTES s4). Own code (no import from o19rk)."""
import itertools, random, collections, sys, os
import numpy as np
def loadK(fn):
    out=[]
    for line in open(fn):
        line=line.strip()
        if ',' not in line: continue
        w=line.split()[-1].split(',')
        if len(w)==17 and all(len(s)==17 for s in w): out.append(np.array([[int(c) for c in s] for s in w],dtype=np.int64))
    return out
def rowbasis(M):
    """reduced row echelon of M mod 3; returns (basis rows B (r x m), pivots)"""
    M=M.copy()%3; r=0; piv=[]
    for c in range(M.shape[1]):
        p=next((i for i in range(r,M.shape[0]) if M[i,c]),None)
        if p is None: continue
        M[[r,p]]=M[[p,r]]; M[r]=(M[r]*M[r,c])%3
        for i in range(M.shape[0]):
            if i!=r and M[i,c]: M[i]=(M[i]-M[i,c]*M[r])%3
        piv.append(c); r+=1
    return M[:r],piv
def factor(Kb):
    B,piv=rowbasis(Kb)          # Kb = X B, X_i = Kb[i,piv] (RREF: B[:,piv]=I)
    X=Kb[:,piv]%3
    assert ((X@B-Kb)%3==0).all()
    return X,B
def minw_left_kernel(Kb,maxw=3):
    """smallest w<=maxw with nonzero c, wt c=w, c^T Kb = 0 (brute force)"""
    n=Kb.shape[0]
    for w in range(1,maxw+1):
        for S in itertools.combinations(range(n),w):
            for co in itertools.product((1,2),repeat=w):
                if co[0]!=1: continue
                if (sum(c*Kb[i] for c,i in zip(co,S))%3==0).all(): return w
    return None
def projpt(v):
    v=tuple(int(a)%3 for a in v)
    if not any(v): return None
    f=next(a for a in v if a)
    return tuple((a*f)%3 for a in v)   # f^{-1}=f in F3
def is_cap(X):
    pts=[projpt(x) for x in X]
    if None in pts or len(set(pts))<len(pts): return False
    r=X.shape[1]
    for i,j,k in itertools.combinations(range(len(X)),3):
        if rowbasis(np.array([X[i],X[j],X[k]]))[0].shape[0]<3: return False
    return True
def hyp_ok(X):
    r=X.shape[1]; bad=0
    for g in itertools.product(range(3),repeat=r):
        if not any(g): continue
        k=int(((X@np.array(g))%3==0).sum())
        if k%3!=2: bad+=1
    return bad
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'data')
files={'t3':os.path.join(D,'k18_t3.txt'),'z19':os.path.join(D,'k18_z19.txt'),'barrier':os.path.join(D,'barrier_K.txt')}
def has29(K):
    t=[0]*8+[2]*9
    return any(sorted(K[i].tolist())==t or sorted(K[:,i].tolist())==t for i in range(17))
I=np.eye(17,dtype=np.int64); J=np.ones((17,17),dtype=np.int64)
for name,fn in files.items():
    Ks=loadK(fn); stat=collections.Counter(); viol=[]
    for idx,K in enumerate(Ks):
        assert (K@K.T==18*(I+J)).all() and (K.T@K==18*(I+J)).all()
        Kb=K%3; X,B=factor(Kb); r=X.shape[1]; Phi,_=factor(Kb.T)
        assert ((X.T@X)%3==0).all() and ((Phi.T@Phi)%3==0).all()
        assert hyp_ok(X)==0 and hyp_ok(Phi)==0
        wr=minw_left_kernel(Kb); wc=minw_left_kernel(Kb.T)   # ker Kb^T (rows), ker Kb (cols)
        # equivalence weight<=3 <=> not cap
        assert (wr is None)==is_cap(X) and (wc is None)==is_cap(Phi), idx
        stat[(r,has29(K),wr,wc)]+=1
        if r<=5 and (wr is None or wc is None): viol.append(idx)
    print(name,len(Ks),'(r,has29,minw_ker_KbT,minw_ker_Kb):count',dict(sorted(stat.items(),key=str)),'violations r<=5:',viol,flush=True)
