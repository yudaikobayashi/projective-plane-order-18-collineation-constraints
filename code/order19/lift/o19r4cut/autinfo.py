import sys, os
sys.path.insert(0, '../o19fullSAT'); sys.path.insert(0, '../o19Ksat')
from gen2 import read_Ks, autK
K = read_Ks('../o19rK/K_r4_all.txt')[0]
m = len(K)
for a in range(m): print(a, ''.join(map(str,K[a])), sorted([v for v in K[a] if v>1], reverse=True))
G = autK(K, True); print('|Aut| incl T', len(G), 'T-elts', sum(g[0] for g in G))
G0 = [g for g in G if g[0]==0]
import itertools
# row orbits / col orbits under G0
def orbits(perms, n):
    par=list(range(n))
    def f(x):
        while par[x]!=x: x=par[x]
        return x
    for pm in perms:
        for i in range(n): par[f(i)]=f(pm[i])
    o={}
    for i in range(n): o.setdefault(f(i),[]).append(i)
    return list(o.values())
print('row orbits', orbits([g[1] for g in G0], m))
print('col orbits', orbits([g[2] for g in G0], m))
H=[g for g in G0 if g[1][12]==12 and g[1][13]==13]
print('|H|',len(H)); print('H row orbits', orbits([g[1] for g in H], m)); print('H col orbits', orbits([g[2] for g in H], m))
