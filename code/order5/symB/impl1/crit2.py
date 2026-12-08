import sys,json,time; import numpy as np
sys.path.insert(0,'../../criterion/impl2'); sys.setrecursionlimit(10000); import bv, io, contextlib
nm=sys.argv[1]; C=json.load(open(f'C_{nm}.json')); t0=time.time(); summ=[]
for n,c in enumerate(C):
    B=np.array(c['B'])
    for side,G in (('t',B.T@B),('d',B@B.T)):
        A=18*np.eye(27,dtype=np.int64)+5-G
        with contextlib.redirect_stdout(io.StringIO()): r,cands,P,mc0=bv.run(f'{nm}#{n}{side}',A)
        c['crit_'+side]=dict(cands=r['cands'],parts=r['parts'],edges=r['edges'],maxclique=r['maxclique'],nx=r['nx_maxclique'])
    summ.append(((c['rt'],c['rd']),c['crit_t']['cands'],c['crit_t']['maxclique'],c['crit_d']['cands'],c['crit_d']['maxclique']))
json.dump(C,open(f'C_{nm}.json','w'))
from collections import Counter
print(Counter(summ)); print('max clique overall', max(max(c['crit_t']['maxclique'],c['crit_d']['maxclique']) for c in C if 'crit_t' in c), round(time.time()-t0,1))
