"""Hyperplane counting in PG(4,3): solve the lemma's system exactly, and test the moment identities on random caps."""
import itertools, random
from fractions import Fraction as F
import numpy as np
# exact solve of a+b+c=121, 2a+5b+8c=680, 2a+20b+56c=3536
A=np.array([[1,1,1],[2,5,8],[2,20,56]]); rhs=[121,17*40,17*16*13]
import sympy as sp
a,b,c=sp.symbols('a b c'); sol=sp.solve([a+b+c-121,2*a+5*b+8*c-680,2*a+20*b+56*c-3536],[a,b,c]); print('solution',sol)
print('4th moment', 60*sol[b]+336*sol[c], 'needed', 17*16*15*4)
# general: for a 17-cap in PG(4,3) with all intersections in {2,5,8,11,...}? also check without the <=10 restriction:
# moment identities on random caps
pts=[p for p in itertools.product(range(3),repeat=5) if any(p) and next(x for x in p if x)==1]
P=np.array(pts); H=pts
def rank3(M):
    M=[list(r) for r in M]; r=0
    for col in range(5):
        p=next((i for i in range(r,len(M)) if M[i][col]%3),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; inv=M[r][col]%3
        M[r]=[(x*inv)%3 for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][col]%3: f=M[i][col]; M[i]=[(x-f*y)%3 for x,y in zip(M[i],M[r])]
        r+=1
    return r
random.seed(1); best=None
for t in range(300):
    order=list(range(len(pts))); random.shuffle(order); S=[]
    for i in order:
        if all(rank3([pts[i],pts[j],pts[k]])==3 for j,k in itertools.combinations(S,2)) and all(rank3([pts[i],pts[j]])==2 for j in S): S.append(i)
    if best is None or len(S)>len(best): best=S
    if len(best)>=17: break
S=best[:17] if len(best)>=17 else best; s=len(S); print('greedy cap size',len(best),'using',s)
k=[int(((P[S]@np.array(h))%3==0).sum()) for h in H]
m=[sum(x for x in k), sum(x*(x-1) for x in k), sum(x*(x-1)*(x-2) for x in k)]
print('moments',m,'predicted',[s*40,s*(s-1)*13,s*(s-1)*(s-2)*4],'max intersection',max(k),'all = 2 mod 3?',all(x%3==2 for x in k))
