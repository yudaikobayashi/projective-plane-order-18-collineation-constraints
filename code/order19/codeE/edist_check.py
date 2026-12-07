# Independent check of edist.cpp (angle B): no log tables over Phi19; work directly in the
# minimal ideal I = even-weight cyclic code of length 19 (a field F_{2^18}, identity e1 = all-ones minus x^0).
# 1) build I's multiplicative group from a generator found by brute force (cyclic convolution mod x^19-1)
# 2) V[r] = weight of g^r, r mod 13797 (check invariance under x-shift)
# 3) w=2: max mu by full scan; w=3: filter (c2,c3) by the 9 weight-2 classes, then full check of survivors.
import numpy as np, sys
FULL=(1<<19)-1
def rot(a,s): s%=19; return ((a<<s)|(a>>(19-s)))&FULL
def cmul(a,b):
    r=0; i=0
    while b:
        if b&1: r^=rot(a,i)
        b>>=1; i+=1
    return r
e1=FULL^1
N=(1<<18)-1; M=N//19
def order_ok(g):
    for p in (3,7,19,73):
        e=N//p; r=e1; a=g
        while e:
            if e&1: r=cmul(r,a)
            a=cmul(a,a); e>>=1
        if r==e1: return False
    return True
# candidate generators: even-weight vectors
g=None
for c in range(3,1<<19):
    if bin(c).count('1')%2==0 and order_ok(c): g=c; break
print('generator in I:',bin(g))
pw=np.zeros(N,dtype=np.int64); a=e1
W=np.zeros(N,dtype=np.int64)
for i in range(N):
    W[i]=bin(a).count('1'); a=cmul(a,g)
assert a==e1
V=W[:M].copy()
assert all((W[i::M]==V[i]).all() for i in range(0,M,1379)), 'shift invariance'
print('hist',dict(zip(*np.unique(V,return_counts=True))))
idx=np.arange(M)
# w=2
best2=max(int((V+V[(idx+c)%M]).min()) for c in range(M))
print('w=2 max mu',best2)
# w=3
R2=np.where(V==2)[0]; print('weight-2 classes',R2)
surv=0; best3=0
for c2 in range(M):
    A=V[(R2+c2)%M]  # 9
    # for each c3: min over r in R2 of 2 + A + V[r+c3]
    mat=V[(R2[:,None]+idx[None,:])%M]  # 9 x M  (c3 index)
    m=(2+A[:,None]+mat).min(axis=0)
    cand=np.where(m>=20)[0]
    for c3 in cand:
        mu=int((V+V[(idx+c2)%M]+V[(idx+c3)%M]).min()); surv+=1
        best3=max(best3,mu)
        if mu>=20: print('FOUND mu>=20',c2,c3,mu)
print('w=3: survivors of weight-2 filter',surv,' max mu among survivors',best3)
