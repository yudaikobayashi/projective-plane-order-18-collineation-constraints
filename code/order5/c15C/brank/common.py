# independent re-implementation (brank)
import json, numpy as np
N=27
def mkB(ps):
    B=np.zeros((N,N),int)
    for i,p in enumerate(ps):
        for k in range(9):
            X=i+3*k; B[X,X]+=1;B[X,(X+1)%N]+=1;B[X,(p[0]+3*k)%N]+=2;B[X,(p[1]+3*k)%N]+=2
    return B
def rk3(M):
    A=np.array(M,dtype=np.int64)%3; r=0; R,C=A.shape
    for c in range(C):
        nz=np.nonzero(A[r:,c])[0]
        if len(nz)==0: continue
        p=r+nz[0]; A[[r,p]]=A[[p,r]]
        if A[r,c]==2: A[r]=(2*A[r])%3
        f=A[:,c].copy(); f[r]=0
        A=(A-np.outer(f,A[r]))%3; r+=1
        if r==R: break
    return r
def Mnorm(G):
    """G = B^T B (or B B^T). Normalised Gram mod 3 with word 0 = 0: M = G - J - u1^T - 1u^T, u_E = G_0E - 1."""
    u=(G[0]-1)%3
    return (G-1-u[:,None]-u[None,:])%3, u
def sym_diag(M):
    """congruence-diagonalise symmetric M over F3; return list of nonzero diagonal entries."""
    A=np.array(M,dtype=np.int64)%3; n=A.shape[0]; d=[]; idx=list(range(n))
    A=A.copy()
    while True:
        n=A.shape[0]
        if n==0 or not A.any(): return d
        diag=np.nonzero(np.diag(A))[0]
        if len(diag)==0:
            i,j=[int(t) for t in np.argwhere(A)[0]]
            # replace row/col i by i+j : new diag = 2A_ij (A_ii=A_jj=0)
            A[i]=(A[i]+A[j])%3; A[:,i]=(A[:,i]+A[:,j])%3
            continue
        k=int(diag[0]); a=int(A[k,k]); d.append(a)
        inv=a  # a^-1 = a in F3
        r=A[k].copy()
        A=(A-inv*np.outer(r,r))%3
        A=np.delete(np.delete(A,k,0),k,1)
def disc(M):
    d=sym_diag(M); return len(d), int(np.prod(d))%3 if d else 1
