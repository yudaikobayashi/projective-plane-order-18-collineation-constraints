import json, itertools, sys
import os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from qstruct import *

out=[]
for i,u in enumerate(D['units']):
    A4, A3, B4, B3, a2, b3, PAIRS, R1, R2 = analyse(u)
    R1s = [r for r in R1 if Eone(PAIRS, r[3], r[4], r[5])]
    R2s = [r for r in R2 if Eone(PAIRS, r[3], r[4], r[5])]
    info=dict(i=i,nR1=len(R1),nR2=len(R2),nR1s=len(R1s),nR2s=len(R2s))
    for r1 in R1s:
        for r2 in R2s:
            P=[sorted(x) for x in r1[2]]; Q=[sorted(x) for x in r2[2]]
            dP=[pm(a-b) for a,b in P]; dQ=[pm(a-b) for a,b in Q]
            perms=[]
            for perm in itertools.permutations(range(3)):
                dd=[]; dis=[]
                for j in range(3):
                    Pj,Qk=r1[2][j],r2[2][perm[j]]; dis.append(len(Pj&Qk)); dd+=cross(Pj,Qk)
                from collections import Counter
                c=Counter(dd); perms.append(dict(perm=perm,disj=dis,dup=sorted(d for d,m in c.items() if m>1)))
            info.setdefault('cases',[]).append(dict(U3=sorted(r1[0]),U3p=sorted(r1[1]),P=P,dP=dP,UE=sorted(r1[3]),V3=sorted(r2[0]),V3p=sorted(r2[1]),Q=Q,dQ=dQ,VE=sorted(r2[3]),perms=perms))
    print(json.dumps(info),flush=True); out.append(info)
json.dump(out,open('detail42.json','w'))
