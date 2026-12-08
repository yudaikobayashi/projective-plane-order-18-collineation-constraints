import sys,json,time; import numpy as np; from lib import group; from filt import build
from collections import defaultdict
nm=sys.argv[1]; t0=time.time()
ADD,AUT,GEN,chi=group(nm); W=np.load(f'W_{nm}.npy'); F=json.load(open(f'F_{nm}.json'))
S=[o for o in F if o['okdisc'] and o['h4'] and o['c2t']<=195 and o['c2d']<=195]
grp=defaultdict(list)
for o in S:
    B=build(W,ADD,o['trip']); G=B.T@B; G2=B@B.T
    # invariant: det, ranks, sorted multiset of G entries per row, and of G2, and spectrum of G
    inv=(o['det'],o['rt'],o['rd'],tuple(sorted(tuple(sorted(r)) for r in G.tolist())),tuple(sorted(tuple(sorted(r)) for r in G2.tolist())),
         tuple(np.round(np.linalg.eigvalsh((G@G).astype(float)),5)))
    grp[inv].append(o)
print(nm,len(S),'invariant groups',len(grp),[(k[1],k[2],len(v)) for k,v in grp.items()],round(time.time()-t0,1))
json.dump([v for v in grp.values()],open(f'G_{nm}.json','w'))
