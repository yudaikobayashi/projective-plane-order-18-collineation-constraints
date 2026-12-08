# A^{-1} criterion (z9z3B, paper Prop. o5crit) for one B (index into final2 alive list), both sides; writes cq/crit/crit_<k>.json
# F exists => 13 pairwise compatible partitions of the 27 words into three (a)-sets (1_S^T A^-1 1_S = 9/13), cross value 1/39, |v&w| <= 5.
import os, sys, json, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0,'../z9z3B')
from cand import candidates
FULL=(1<<27)-1
def bits(m): return [i for i in range(27) if m>>i&1]
def crit(A):
    masks,Ae,nf=candidates(A); masks=[int(m) for m in masks]; S=set(masks)
    parts=sorted({tuple(sorted((a,b,FULL^a^b))) for a in masks for b in masks if a&b==0 and (FULL^a^b) in S})
    val={}
    def ip(x,y): return sum(Ae[i][j] for i in bits(x) for j in bits(y))
    def comp(p,q):
        for x in p:
            for y in q:
                if bin(x&y).count('1')>5: return False
                key=(min(x,y),max(x,y))
                if key not in val: val[key]=ip(x,y)
                if val[key]!=Fr(1,39): return False
        return True
    n=len(parts); adj=[set(j for j in range(n) if j!=i and comp(parts[i],parts[j])) for i in range(n)]
    best=[]
    def expand(R,P):
        nonlocal best
        if len(R)>len(best): best=R[:]
        if len(R)+len(P)<=len(best): return
        for v in sorted(P):
            if len(R)+len(P)<=len(best): return
            expand(R+[v],P&adj[v]); P=P-{v}
    expand([],set(range(n)))
    return dict(sets=len(masks),partitions=n,maxclique=len(best))
k=int(sys.argv[1]); L=json.load(open('final2.json')); alive=[o for o in L if o['alive']]
o=alive[k]; f=o['file']; idx=o['idx']
B=np.load(f)[idx].astype(np.int64); out={'file':f,'idx':idx}
for side,M in (('t',B),('d',B.T)):
    A=18*np.eye(27,dtype=np.int64)+5-M.T@M
    out[side]=crit(A); print(side,out[side],flush=True)
os.makedirs('cq/crit',exist_ok=True); json.dump(out,open(f'cq/crit/crit_{k}.json','w'))
