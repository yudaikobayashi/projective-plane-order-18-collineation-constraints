# Level 2 as linear algebra: rank g1 = 2 dim M(X0) + rank(S|K0), S = Bbar^T B1 - B1^T Bbar (antisymmetric, linear in B1).
# Condition 3 m3 + 2 m2 <= 13 with m2 = 2e + rank(S|K0), e = dim M(X0) - m3.  So rank(S|K0) <= rho := (13-3m3-4e)//2.
# Dual side: Bbar -> Bbar^T, B1 -> -B1^T.
import sys, numpy as np
from lib import rank3, null3, form_rank_disc, U9
from lift import TYPES
def side_data(Bb):
    M=(Bb.T@Bb)%3; m3=form_rank_disc(U9.T@M@U9)[0]; dMX=rank3(M@U9); e=dMX-m3
    K=null3(np.vstack([M,np.ones((1,9),int)])); rho=(13-3*m3-4*e)//2
    return m3,e,K,rho
def analyse(ty):
    Bb=np.array([[2*TYPES[t][0]+TYPES[t][1] for t in r] for r in ty]); B3=Bb%3
    # gauge forest on H
    par=list(range(18))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    forest=set()
    for i in range(9):
        for j in range(9):
            if B3[i,j]:
                a,b=find(i),find(9+j)
                if a!=b: par[a]=b; forest.add((i,j))
    free=[(i,j) for i in range(9) for j in range(9) if ty[i,j] and (i,j) not in forest]
    nz=[k for k,(i,j) in enumerate(free) if B3[i,j]==0]      # {2,1} blocks: B1 must be nonzero
    out=[]; eqs=[]
    for side in (0,1):
        A=Bb if side==0 else Bb.T
        m3,e,K,rho=side_data(A%3)
        out.append((m3,e,K.shape[1],rho))
        if rho<0: return dict(sides=out,dead=True)
        if rho==0:
            # S|K0 = 0 : for each pair (x,z) of K basis, linear form in free vars
            for a in range(K.shape[1]):
                for b in range(a+1,K.shape[1]):
                    x,z=K[:,a],K[:,b]; row=[]
                    for (i,j) in free:
                        E=np.zeros((9,9),int); E[i,j]=1
                        B1=E if side==0 else (-E.T)%3
                        S=(A.T@B1-B1.T@A)%3
                        row.append(int(x@S@z)%3)
                    eqs.append(row)
    nfree=len(free)
    rk=rank3(np.array(eqs)) if eqs else 0
    return dict(sides=out,dead=False,nfree=nfree,n21=len(nz),eqrank=rk,sol_dim=nfree-rk)
if __name__=="__main__":
    A=np.load(sys.argv[1]); W=np.load(sys.argv[2]) if len(sys.argv)>2 else None
    from collections import Counter
    c=Counter(); res=[]
    for k,ty in enumerate(A):
        r=analyse(ty); res.append(r)
        key=(tuple((s[0],s[1],s[3]) for s in r['sides']), 'dead' if r['dead'] else (r['nfree'],r['sol_dim']))
        c[key]+=1
    for k,v in sorted(c.items(),key=lambda t:-t[1])[:25]: print(v,k)
    import pickle; pickle.dump(res,open(sys.argv[1].replace('.npy','_l2.pkl'),'wb'))
