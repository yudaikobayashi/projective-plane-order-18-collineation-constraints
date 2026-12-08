# B-level filters on enumerated Gamma-invariant B: c2<=195 (both sides), r<=13 (both sides), disc (r=13 -> 1), H4.
import sys,json,time; import numpy as np; from lib import group
from math import isqrt
import flint
def build(W,ADD,trip):
    NEG=np.array([list(ADD[x]).index(0) for x in range(9)])
    B=np.zeros((27,27),np.int64)
    for i,a in enumerate(trip):
        for g in range(9):
            for j in range(3):
                for h in range(9):
                    B[i*9+g,j*9+h]=W[a][j*9+ADD[h][NEG[g]]]
    return B
def rank3_batch(M):  # M: K x n x n int, returns ranks mod 3
    M=M%3; K,n,_=M.shape; r=np.zeros(K,int); M=M.copy(); row=np.zeros(K,int)
    ar=np.arange(K)
    for c in range(n):
        # find pivot in rows >= row[k]
        cand=(M[:,:,c]!=0)&(np.arange(n)[None,:]>=row[:,None])
        has=cand.any(1); p=np.argmax(cand,1)
        k=ar[has]; pk=p[has]; rk=row[has]
        tmp=M[k,pk].copy(); M[k,pk]=M[k,rk]; M[k,rk]=tmp
        piv=M[k,rk]  # rows
        inv=np.where(piv[:,c]==1,1,2)
        piv=(piv*inv[:,None])%3; M[k,rk]=piv
        f=M[k,:,c].copy(); f[np.arange(len(k)),rk]=0
        M[k]=(M[k]-f[:,:,None]*piv[:,None,:])%3
        row[has]+=1
    return row
def form1perp(G):  # restrict to 1perp basis e_i - e_26
    V=np.zeros((27,26),np.int64); V[:26]=np.eye(26,dtype=np.int64); V[26]=-1
    return np.einsum('ia,kij,jb->kab',V,G,V)
def disc3(Q):  # Q: n x n over F3 symmetric; det of nondegenerate part mod 3 via principal minor on basis rows
    Q=[[int(x)%3 for x in r] for r in Q]; n=len(Q)
    # pick maximal independent set of rows S, then det Q[S,S]
    rows=[]; basis=[]
    for i in range(n):
        v=Q[i][:]
        for (b,p) in basis:
            if v[p]: f=v[p]*b[p]%3; v=[(x-f*y)%3 for x,y in zip(v,b)]  # b[p]==1 normalized
        nz=[c for c in range(n) if v[c]]
        if nz:
            p=nz[0]; inv=1 if v[p]==1 else 2; v=[x*inv%3 for x in v]; basis.append((v,p)); rows.append(i)
    sub=flint.nmod_mat([[Q[i][j] for j in rows] for i in rows],3)
    return len(rows), int(sub.det())
if __name__=='__main__':
    nm=sys.argv[1]; t0=time.time()
    ADD,AUT,GEN,chi=group(nm); W=np.load(f'W_{nm}.npy'); T=json.load(open(f'B_{nm}.json'))
    Bs=np.array([build(W,ADD,t) for t in T]); K=len(Bs)
    G=np.einsum('kei,kej->kij',Bs,Bs); G2=np.einsum('kie,kje->kij',Bs,Bs)
    def c2(G):
        a=5-G; idx=np.arange(27); a[:,idx,idx]=0; return (a*(a-1)//2).sum(2).max(1)
    c2t=c2(G); c2d=c2(G2)
    rt=rank3_batch(form1perp(G)); rd=rank3_batch(form1perp(G2))
    print(nm,'K',K,'c2t ok',(c2t<=195).sum(),'c2d ok',(c2d<=195).sum(), 'both',((c2t<=195)&(c2d<=195)).sum(),round(time.time()-t0,1))
    from collections import Counter
    print('rank pairs (t,d):',sorted(Counter(zip(rt.tolist(),rd.tolist())).items())[:40])
    sel=np.nonzero((rt<=13)&(rd<=13))[0]
    print('r<=13 both:',len(sel), ' with c2 both:',((c2t[sel]<=195)&(c2d[sel]<=195)).sum())
    out=[]
    for k in sel:
        Qt=form1perp(G[k:k+1])[0]; Qd=form1perp(G2[k:k+1])[0]
        rt_,dt=disc3(Qt); rd_,dd=disc3(Qd)
        assert rt_==rt[k] and rd_==rd[k]
        okdisc=(rt_<13 or dt==1) and (rd_<13 or dd==1)
        A=18*np.eye(27,dtype=np.int64)+5-G[k]
        d=int(flint.fmpz_mat(A.tolist()).det()); base=3**12*13
        h4 = d==0 or (d%base==0 and isqrt(d//base)**2==d//base)
        out.append(dict(k=int(k),trip=T[k],rt=int(rt_),dt=dt,rd=int(rd_),dd=dd,c2t=int(c2t[k]),c2d=int(c2d[k]),det=d,okdisc=okdisc,h4=h4))
    json.dump(out,open(f'F_{nm}.json','w'))
    print('disc ok',sum(o['okdisc'] for o in out),'h4 ok',sum(o['h4'] for o in out),'all',sum(o['okdisc'] and o['h4'] and o['c2t']<=195 and o['c2d']<=195 for o in out), 'det0',sum(o['det']==0 for o in out),round(time.time()-t0,1))
