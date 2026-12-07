# sharply transitive subsets of PGL(2,16) (and PGammaL) on PG(1,16): are they cosets of Singer C17?
import random, itertools, sys, time
# GF(16) with x^4+x+1
def mul(a,b):
    r=0
    while b:
        if b&1: r^=a
        b>>=1; a<<=1
        if a&16: a^=0b10011
    return r
inv=[0]*16
for a in range(1,16):
    for b in range(1,16):
        if mul(a,b)==1: inv[a]=b
INF=16
def mob(a,b,c,d,u):
    if u==INF: return INF if c==0 else mul(a,inv[c])
    num=mul(a,u)^b; den=mul(c,u)^d
    if den==0: return INF
    return mul(num,inv[den])
def frob(u,k):
    if u==INF: return u
    for _ in range(k): u=mul(u,u)
    return u
G=set()
for a,b,c,d in itertools.product(range(16),repeat=4):
    if mul(a,d)^mul(b,c):
        G.add(tuple(mob(a,b,c,d,u) for u in range(17)))
PGL=sorted(G)
GAM=set()
for g in PGL:
    for k in range(4):
        GAM.add(tuple(g[frob(u,k)] for u in range(17)))
GAM=sorted(GAM)
print(len(PGL),len(GAM))
def compose(g,h): return tuple(g[h[u]] for u in range(17))  # g after h
def ider(g): return all(g[u]!=u for u in range(17))
def disjoint(g,h): return all(g[u]!=h[u] for u in range(17))
idp=tuple(range(17))
def search(group,trials,seed=1):
    random.seed(seed)
    D=[g for g in group if ider(g)]
    found=0;noncoset=0
    for t in range(trials):
        S=[idp]; cand=D[:]
        random.shuffle(cand)
        while cand and len(S)<17:
            g=cand.pop()
            S.append(g)
            cand=[h for h in cand if disjoint(g,h)]
        if len(S)==17:
            found+=1
            Ss=set(S)
            isgrp=all(compose(a,b) in Ss for a in S for b in S)
            if not isgrp: noncoset+=1; ex=S
    return found,noncoset
t=time.time()
print('PGL',search(PGL,300),time.time()-t)
t=time.time()
print('PGammaL',search(GAM,100),time.time()-t)
