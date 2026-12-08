# export class k of c15Q/final1_surv.npy (read only) to job_<k>.txt for l3c.exe. Same setup as c15Q/lift2.py analyse().
import sys; sys.dont_write_bytecode=True
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
H=os.path.dirname(os.path.abspath(__file__)); T=os.path.dirname(H)
sys.path.insert(0,os.path.join(T,'c15K'))
from lib import null3
from lift import TYPES, arrangements, b1 as b1of
from l2lin import side_data
def export(ty,fn):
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
    lin=[]; checks=[]
    for side in (0,1):
        A=Bb%3 if side==0 else (Bb.T)%3
        m3,e,K,rho=side_data(A)
        if rho<0: open(fn,'w').write('DEAD\n'); return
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
    N=np.eye(nv,dtype=np.int64) if not lin else null3(np.array(lin)%3).T.astype(np.int64)
    dim=len(N)
    opts={}
    for (i,j) in blocks:
        g={}
        for c in arrangements(ty[i,j]): g.setdefault(b1of(c),[]).append(c)
        opts[(i,j)]=g
    fixed=np.zeros((9,9,3),np.int64)
    for (i,j) in forest: fixed[i,j]=opts[(i,j)][0][0]
    L=[f'{nv} {dim} {len(checks)}', ' '.join(f'{i} {j}' for i,j in free), ' '.join('1' if v in n21 else '0' for v in range(nv)),
       ' '.join(map(str,fixed.ravel()))]
    for v,(i,j) in enumerate(free):
        for x in range(3):
            lst=opts[(i,j)].get(x,[])
            if v not in n21: lst=lst[:1]
            L.append(f'{len(lst)} '+' '.join(' '.join(map(str,c)) for c in lst))
    for r in N: L.append(' '.join(map(str,r)))
    for Cv,rho in checks:
        L.append(f'{rho} {Cv.shape[1]}'); L.append(' '.join(map(str,Cv.ravel())))
    open(fn,'w').write('\n'.join(L)+'\n')
if __name__=="__main__":
    S=np.load(os.path.join(T,'c15Q','final1_surv.npy'))
    for k in map(int,sys.argv[1:]): export(S[k],os.path.join(H,f'job_{k}.txt')); print('exported',k)
