import sys,json,time; import numpy as np, networkx as nx; from lib import group; from filt import build
from networkx.algorithms.isomorphism import GraphMatcher
nm=sys.argv[1]; t0=time.time()
ADD,AUT,GEN,chi=group(nm); W=np.load(f'W_{nm}.npy'); F=json.load(open(f'F_{nm}.json'))
S=[o for o in F if o['okdisc'] and o['h4'] and o['c2t']<=195 and o['c2d']<=195]
def graph(B):
    g=nx.Graph()
    for i in range(27): g.add_node(('r',i),s=0); g.add_node(('c',i),s=1)
    for i in range(27):
        for j in range(27):
            if B[i,j]: g.add_edge(('r',i),('c',j),v=int(B[i,j]))
    return g
groups={}
for o in S:
    B=build(W,ADD,o['trip']); g=graph(B)
    h=nx.weisfeiler_lehman_graph_hash(g,node_attr='s',edge_attr='v',iterations=4)
    inv=(h,o['rt'],o['rd'],o['det'])
    reps=groups.setdefault(inv,[])
    for (g2,o2) in reps:
        if GraphMatcher(g,g2,node_match=lambda a,b:a['s']==b['s'],edge_match=lambda a,b:a['v']==b['v']).is_isomorphic():
            break
    else:
        reps.append((g,o))
classes=[o for v in groups.values() for (g,o) in v]
for c in classes: c['B']=build(W,ADD,c['trip']).tolist()
json.dump(classes,open(f'C_{nm}.json','w'))
print(nm,'survivors',len(S),'iso classes',len(classes),[(c['rt'],c['rd']) for c in classes],round(time.time()-t0,1))
