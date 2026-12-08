# export tables for the C level-1 search (cq/oqbfs.c)
import sys, pickle, numpy as np
sys.argv=[sys.argv[0]]
src=open('bfs6.py',encoding='utf8').read().split("stats={")[0]
exec(src)
from oq import P, NORM, FIRST
with open('cq/tables.txt','w') as f:
    f.write(f"{n}\n")
    for i in range(n): f.write(' '.join(map(str,list(T[i])+list(O[i])+list(EE[i])+list(TY[i])))+'\n')
    for i in range(n): f.write(''.join('1' if x else '0' for x in C[i])+'\n')
    f.write(f"{len(P)}\n")
    for i in range(len(P)): f.write(' '.join(map(str,P[i]))+'\n')
    ks=sorted(FIRST); f.write(f"{len(ks)}\n")
    for k in ks: f.write(f"{k} {len(FIRST[k])} "+' '.join(map(str,FIRST[k]))+'\n')
for L in (4,5):
    cur=pickle.load(open(f'bfs6_lev{L}.pkl','rb'))
    with open(f'cq/lev{L}.txt','w') as f:
        f.write(f"{len(cur)}\n")
        for s in cur: f.write(' '.join(map(str,s))+'\n')
print('ok',n,len(P))
