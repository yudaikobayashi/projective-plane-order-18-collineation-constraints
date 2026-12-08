# impl1: F3[C3]-module invariants of a t-invariant B (t: 9 free 3-cycles on rows/cols)
import numpy as np
def full(rows):
    """rows: 9x27 representatives r_i; B[(i,a),(j,b)] = r_i[3j+(b-a)%3]"""
    B=np.zeros((27,27),int)
    for i,r in enumerate(rows):
        c=np.asarray(r).reshape(9,3)
        for a in range(3):
            for j in range(9):
                for b in range(3): B[3*i+a,3*j+b]=c[j,(b-a)%3]
    return B
def rref3(M):
    M=np.array(M,dtype=np.int64)%3; n,m=M.shape; r=0; piv=[]
    for c in range(m):
        p=np.nonzero(M[r:,c])[0]
        if len(p)==0: continue
        p=p[0]+r; M[[r,p]]=M[[p,r]]
        if M[r,c]==2: M[r]=(2*M[r])%3
        nzr=np.nonzero(M[:,c])[0]
        for k in nzr:
            if k!=r: M[k]=(M[k]-M[k,c]*M[r])%3
        piv.append(c); r+=1
        if r==n: break
    return M[:r],piv
def rank3(M): return len(rref3(M)[1])
def null3(M):
    """basis of right kernel (columns) mod 3"""
    M=np.array(M)%3; n,m=M.shape; R,piv=rref3(M); free=[c for c in range(m) if c not in piv]
    K=[]
    for f in free:
        v=np.zeros(m,np.int64); v[f]=1
        for i,p in enumerate(piv): v[p]=(-R[i,f])%3
        K.append(v)
    return np.array(K).T if K else np.zeros((m,0),np.int64)
def det3(M):
    M=np.array(M,dtype=np.int64)%3; n=len(M); d=1
    for c in range(n):
        p=np.nonzero(M[c:,c])[0]
        if len(p)==0: return 0
        p=p[0]+c
        if p!=c: M[[c,p]]=M[[p,c]]; d=-d
        d=d*M[c,c]; inv=M[c,c]  # inverse of 1 is 1, of 2 is 2
        for k in range(c+1,n):
            if M[k,c]: M[k]=(M[k]-M[k,c]*inv*M[c])%3
    return d%3
def form_rank_disc(G):
    """rank and discriminant (1 or 2) of the symmetric form G (mod 3), via a principal nonsingular block"""
    G=np.array(G)%3; R,piv=rref3(G); r=len(piv)
    # rows of G spanning: pick independent rows S; G[S,S] nonsingular for symmetric G
    R2,S=rref3(G.T); S=list(S)
    if r==0: return 0,1
    return r, det3(G[np.ix_(S,S)])
U27=np.zeros((27,26),int)
for i in range(26): U27[i,i]=1; U27[26,i]=-1
U9=np.zeros((9,8),int)
for i in range(8): U9[i,i]=1; U9[8,i]=-1
Tm=np.zeros((27,27),int)
for i in range(9):
    for a in range(3): Tm[3*i+(a+1)%3,3*i+a]=1     # t: e_(i,a) -> e_(i,a+1)
NU=(Tm-np.eye(27,dtype=int))
def bbar(B): return B.reshape(9,3,9,3).sum(3)[:,0,:]   # orbit sums (row (i,0), col cycle j)
def invariants(B):
    """side t: form G=B^T B on 1perp (columns). returns dict"""
    out={}
    BU=B@U27
    g=[ (BU.T@np.linalg.matrix_power(NU,k)@BU)%3 for k in range(3)]
    out['r'],out['disc']=form_rank_disc(g[0])
    rk=[rank3(x) for x in g]     # dim nu^k N
    m3=rk[2]; m2=rk[1]-2*m3; m1=rk[0]-m2-m3 - (rk[1]-m3)  # blocks: c=rk0-rk1, >=2: rk1-rk2, >=3: rk2
    c=rk[0]-rk[1]; ge2=rk[1]-rk[2]; ge3=rk[2]
    out['Ntype']=(c-ge2, ge2-ge3, ge3)   # (m1,m2,m3)
    Bb=bbar(B); out['m3bar']=form_rank_disc(U9.T@Bb.T@Bb@U9)
    K=null3(B); out['dimker']=K.shape[1]
    out['kappa']=null3(np.vstack([B%3,np.ones((1,27),int)])).shape[1]
    # Smith type over R
    Y=NU  # y acts on column side the same way (same convention for columns)
    rB=rank3(B); r1=rank3(B@Y); r2=rank3(B@Y@Y)
    s0=r2; s1=r1-2*s0; s2=rB-3*s0-2*s1; s3=9-s0-s1-s2
    out['smith']=(s0,s1,s2,s3); out['rankB']=rB
    return out
