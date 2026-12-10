import json
p=19
D=json.load(open('surv42.json'))
def fam_key(cells):  # AGL(1,19) canonical form of the family of big cells (list of sets), allowing 0
    best=None
    for u in range(1,p):
        for t in range(p):
            k=tuple(sorted(tuple(sorted((u*x+t)%p for x in c)) for c in cells))
            if best is None or k<best: best=k
    return best
fams={}
for i,u in enumerate(D['units']):
    A=[u['A']['14'],u['A']['12']]; B=[u['B']['15'],u['B']['13']]
    ka=fam_key(A); kb=fam_key(B)
    fams.setdefault(ka,len(fams)); fams.setdefault(kb,len(fams))
    print(i,u['cube'],u['t'],'A4',A[0],'A3',A[1],'B4',B[0],'B3',B[1],'famA',fams[ka],'famB',fams[kb],'spec',u['spec'],'pairs',u['pairs'])
for k,v in fams.items(): print(v,k)
