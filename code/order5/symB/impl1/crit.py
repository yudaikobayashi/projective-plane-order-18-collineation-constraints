import sys,json,time; import numpy as np, networkx as nx
sys.path.insert(0,'../../criterion/impl2'); import bv
from dedupe_util import graph, iso
nm=sys.argv[1]; C=json.load(open(f'C_{nm}.json'))
known={}
for k in range(4): known[f'Z9:Z3 cls{k}']=np.load(f'../../criterion/data/B_cls{k}.npy')
known['s1cyc#20']=np.load('../../criterion/impl1/s20_B_t.npy')  # run criterion/impl1/s20.py first
for n,c in enumerate(C):
    B=np.array(c['B']); g=graph(B)
    ids=[k for k,K in known.items() if iso(g,graph(K)) or iso(g,graph(K.T))]
    for side,G in (('t',B.T@B),('d',B@B.T)):
        A=18*np.eye(27,dtype=np.int64)+5-G
        r,cands,P,mc0=bv.run(f'{nm}#{n}{side}',A)
        c['crit_'+side]=dict(cands=r['cands'],parts=r['parts'],edges=r['edges'],maxclique=r['maxclique'])
    c['known']=ids
    print(n,(c['rt'],c['rd']),ids,c['crit_t'],c['crit_d'],flush=True)
json.dump(C,open(f'C_{nm}.json','w'))
