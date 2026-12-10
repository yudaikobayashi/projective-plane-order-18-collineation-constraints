import itertools
p=19; Z=set(range(p))
L={pow(4,k,p):k for k in range(9)}
def cls(d): d%=p; return L[d*d%p] # class of +-d -> log of its square... use square rep
def cl(d):
    d%=p; s=d if d in L else (-d)%p; return L[s]
fams=set()
for T4 in itertools.combinations(range(p),4):
    if 0 not in T4: continue
    d4=[(a-b)%p for a in T4 for b in T4 if a!=b]
    if len(set(d4))<12: continue
    for T3 in itertools.combinations(range(p),3):
        d3=[(a-b)%p for a in T3 for b in T3 if a!=b]
        if set(d3)|set(d4)!=Z-{0} or len(set(d3))<6 or set(T3)&set(T4): continue
        best=min(tuple(sorted(tuple(sorted((u*x+t)%p for x in c)) for c in (T4,T3))) for u in range(1,p) for t in range(p))
        fams.add(best)
for f in sorted(fams):
    T4,T3=f; c3=sorted(set(cl(a-b) for a in T3 for b in T3 if a!=b)); c4=sorted(set(cl(a-b) for a in T4 for b in T4 if a!=b))
    print(f,'log-classes 3:',c3,'4:',c4)
