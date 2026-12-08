# Gamma-invariant B: Gamma of order 9 (Z9 or Z3^2) acting semiregularly with 3 orbits on rows and on columns.
# B[(i,g),(j,h)] = b_ij(h-g).  A "word" = row orbit i = array w[j*9+h] = b_ij(h).
import itertools, numpy as np
def group(name):
    if name=='Z9':
        el=[(a,) for a in range(9)]; add=lambda x,y:((x[0]+y[0])%9,)
        auts=[(lambda g,u=u:((u*g[0])%9,)) for u in (1,2,4,5,7,8)]
        gens=[(1,)]
        chi=np.array([[np.exp(2j*np.pi*k*g[0]/9) for g in el] for k in range(9)])
    else:
        el=[(a,b) for a in range(3) for b in range(3)]; add=lambda x,y:((x[0]+y[0])%3,(x[1]+y[1])%3)
        mats=[m for m in itertools.product(range(3),repeat=4) if (m[0]*m[3]-m[1]*m[2])%3]
        auts=[(lambda g,m=m:((m[0]*g[0]+m[1]*g[1])%3,(m[2]*g[0]+m[3]*g[1])%3)) for m in mats]
        gens=[(1,0),(0,1)]
        chi=np.array([[np.exp(2j*np.pi*(k*g[0]+l*g[1])/3) for g in el] for k in range(3) for l in range(3)])
    idx={g:i for i,g in enumerate(el)}
    ADD=np.array([[idx[add(x,y)] for y in el] for x in el])
    AUT=[np.array([idx[a(g)] for g in el]) for a in auts]
    GEN=[idx[g] for g in gens]
    return ADD,AUT,GEN,chi
def shiftperm(ADD,t):
    # permutation of 27 cells: (j,h) -> (j,h+t) ; returns P with new[P[c]] = old[c]
    return np.array([j*9+ADD[h][t] for j in range(3) for h in range(9)])
def words(ADD,chi):
    W=[]
    for p2 in itertools.combinations(range(27),2):
        rest=[c for c in range(27) if c not in p2]
        for p1 in itertools.combinations(rest,2):
            w=np.zeros(27,np.int8); w[list(p2)]=2; w[list(p1)]=1; W.append(w)
    W=np.array(W)
    # self row-delta: autocorr at t!=0: sum_c w[c] w[c+t]
    S=[shiftperm(ADD,t) for t in range(9)]
    Wi=W.astype(np.int32)
    auto=np.stack([(Wi*Wi[:,np.argsort(S[t])]).sum(1) for t in range(9)],1)  # w[c]*w[shift^-1]... symmetric anyway
    ok=(auto[:,1:]<=5).all(1)
    F=np.einsum('njh,kh->njk',W.reshape(-1,3,9).astype(float),chi)
    pw=(np.abs(F)**2).sum(1)
    ok&=(pw[:,0]<=24+1e-9)&(pw[:,1:].max(1)<=18+1e-9)
    return W[ok]
