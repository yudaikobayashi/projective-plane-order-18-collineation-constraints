# Common: split MacWilliams for F = Chat^sigma (sigma order 5, n=18), exact parametrization + LP with exact Farkas check.
import flint, itertools, numpy as np
from math import comb
from functools import lru_cache
from scipy.optimize import linprog
Q=flint.fmpq
@lru_cache(None)
def K(k,x,n): return sum((-1)**j*comb(x,j)*comb(n-x,k-j) for j in range(k+1))

# PG(2,3)
pts=[]
for v in itertools.product(range(3),repeat=3):
    if any(v) and next(x for x in v if x)==1: pts.append(v)
LINES=[frozenset(i for i,p in enumerate(pts) if sum(a*b for a,b in zip(p,l))%3==0) for l in pts]
assert all(len(L)==4 for L in LINES)

def solve_param(types, blocks, half, fixed, rep):
    """MacWilliams over blocks; unknowns = rep classes not fixed. Returns (unk, consts, coefmatrix over free) or None if inconsistent."""
    unk=sorted({rep[t] for t in types if t not in fixed})
    col={t:i for i,t in enumerate(unk)}
    nu=len(unk)
    rows=[]
    for tp in types:
        row=[0]*(nu+1)
        for t in types:
            c=1
            for k,(x,n) in enumerate(zip(t,blocks)):
                c*=K(tp[k],x,n)
                if c==0: break
            if t==tp: c-=2**half
            if c==0: continue
            if t in fixed: row[-1]-=c*fixed[t]
            else: row[col[rep[t]]]+=c
        if any(row): rows.append(row)
    M=flint.fmpz_mat(len(rows),nu+1,[x for r in rows for x in r])
    R,den,rk=M.rref()   # fmpz rref: R/den
    piv=[]
    for i in range(rk):
        j=next(j for j in range(nu+1) if R[i,j]!=0); piv.append(j)
    if nu in piv: return None
    free=[j for j in range(nu) if j not in piv]
    # x_piv[i] = (R[i,nu] - sum_f R[i,f] x_f)/R[i,piv]
    expr={}
    for i,j in enumerate(piv):
        d=R[i,j]
        expr[j]=(Q(R[i,nu],d),[Q(-R[i,f],d) for f in free])
    for k,f in enumerate(free):
        expr[f]=(Q(0),[Q(1) if kk==k else Q(0) for kk in range(len(free))])
    return unk,free,expr

def lp_check(unk,free,expr,lower,verbose=False,objective=None):
    """constraints: x_u >= lower[u] for all u. Returns ('feasible', y) or ('infeasible', certificate verified exactly)."""
    nf=len(free)
    G=[];h=[];names=[]
    for j,u in enumerate(unk):
        c0,co=expr[j]
        # c0 + co.y >= lower
        G.append(co); h.append(Q(lower.get(u,0))-c0); names.append(u)
    if nf==0:
        bad=[names[i] for i in range(len(G)) if h[i]>0]
        return ('infeasible' if bad else 'feasible', bad)
    Gf=np.array([[float(x) for x in r] for r in G]); hf=np.array([float(x) for x in h])
    sc=np.maximum(np.abs(Gf).max(axis=1),1e-300); sc=np.maximum(sc,np.abs(hf)*0+1e-300)
    Gs=Gf/sc[:,None]; hs=hf/sc
    # Farkas: lambda>=0, G^T lambda = 0, h^T lambda maximal, lambda<=1
    res=linprog(-hs,A_eq=Gs.T,b_eq=np.zeros(nf),bounds=[(0,1)]*len(G),method='highs')
    if res.status==0 and -res.fun>1e-7:
        lam=res.x
        I=[i for i in range(len(G)) if lam[i]>1e-9]
        # exact: nullspace of G_I^T
        A=flint.fmpq_mat(nf,len(I),[G[i][k] for k in range(nf) for i in I])
        # solve via rref of A
        R,rk=A.rref()
        piv=[next(j for j in range(len(I)) if R[r,j]!=0) for r in range(rk)]
        freec=[j for j in range(len(I)) if j not in piv]
        # try: set free lambdas to rationalized float values, solve pivots
        from fractions import Fraction
        lamI=[None]*len(I)
        for j in freec: lamI[j]=Q(Fraction(lam[I[j]]/sc[I[j]]*1.0).limit_denominator(10**12).numerator, Fraction(lam[I[j]]/sc[I[j]]).limit_denominator(10**12).denominator)
        for r,j in enumerate(piv):
            lamI[j]=-sum((R[r,f]*lamI[f] for f in freec),Q(0))
        ok=all(x>=0 for x in lamI) and sum((lamI[k]*h[I[k]] for k in range(len(I))),Q(0))>0
        # verify G^T lam = 0
        ok=ok and all(sum((lamI[k]*G[I[k]][c] for k in range(len(I))),Q(0))==0 for c in range(nf))
        return ('infeasible' if ok else 'infeasible(float-only)', [names[I[k]] for k in range(len(I))])
    # primal feasibility
    res2=linprog(np.zeros(nf) if objective is None else objective,A_ub=-Gs,b_ub=-hs,bounds=[(None,None)]*nf,method='highs')
    return ('feasible' if res2.status==0 else f'unclear({res.status},{res2.status})', res2.x if res2.status==0 else None)

def interior_check(unk,free,expr,lower):
    """find y with all constraints satisfied exactly (rationalize a max-slack float point)."""
    from fractions import Fraction
    nf=len(free)
    G=[];h=[]
    for j,u in enumerate(unk):
        c0,co=expr[j]; G.append(co); h.append(Q(lower.get(u,0))-c0)
    Gf=np.array([[float(x) for x in r] for r in G]); hf=np.array([float(x) for x in h])
    sc=np.abs(Gf).max(axis=1); sc[sc==0]=1
    # rows with G=0: need h<=0
    if any(h[i]>0 for i in range(len(G)) if all(x==0 for x in G[i])): return False,None
    Gs=Gf/sc[:,None]; hs=hf/sc
    # max t: Gs y - t >= hs, t<=1
    A=np.hstack([-Gs,np.ones((len(G),1))]); c=np.zeros(nf+1); c[-1]=-1
    res=linprog(c,A_ub=A,b_ub=-hs,bounds=[(None,None)]*nf+[(None,1)],method='highs')
    if res.status!=0: return False,('lpstatus',res.status)
    y=[Q(Fraction(v).limit_denominator(10**15).numerator,Fraction(v).limit_denominator(10**15).denominator) for v in res.x[:nf]]
    ok=all(sum((G[i][k]*y[k] for k in range(nf) if G[i][k]!=0),Q(0))>=h[i] for i in range(len(G)))
    return ok,(-res.fun)
