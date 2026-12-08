# A^{-1} criterion (copy of c15Q/crit_one.py's crit, z9z3B/cand.py) + (Q) (o5AinvV/qv.py) for alive B of class k, both sides.
# usage: python crith.py k [step]   -> crit_<k>.jsonl (one line per alive index, resumable)
import os, sys, json, time, numpy as np
sys.dont_write_bytecode=True
sys.path.insert(0,'..'); import _prio; _prio.below_normal()
from fractions import Fraction as Fr
sys.path.insert(0,'../z9z3B'); from cand import exact_inv
import ctypes
_dll=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'cand9.dll'))
_dll.cand9.restype=ctypes.c_int
_dll.cand9.argtypes=[ctypes.c_void_p,ctypes.c_double,ctypes.c_double,ctypes.c_void_p,ctypes.c_int]
def candidates(A, tol=1e-6):
    # same as z9z3B/cand.py candidates (float prefilter, then exact Fraction check), prefilter in C (cand9.dll)
    Ai=np.ascontiguousarray(np.linalg.inv(A.astype(float))); out=np.zeros(1<<20,np.int64)
    n=_dll.cand9(Ai.ctypes.data,9/13,tol,out.ctypes.data,len(out)); assert n<=len(out)
    Ae=exact_inv(A); keep=[]
    for m in out[:n]:
        S=[i for i in range(27) if int(m)>>i&1]
        if sum(Ae[i][j] for i in S for j in S)==Fr(9,13): keep.append(int(m))
    return np.array(keep,dtype=np.int64), Ae, n
argv=sys.argv; sys.argv=[argv[0]]
sys.path.insert(0,'../o5AinvV'); import qv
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
if __name__=="__main__":
    k=int(argv[1]); B=np.load(f'uniq_{k}.npy').astype(np.int64); al=json.load(open(f'alive_{k}.json'))
    fn=f'crit_{k}.jsonl'; done={json.loads(l)['i'] for l in open(fn)} if os.path.exists(fn) else set()
    with open(fn,'a') as f:
        for i in al:
            if i in done: continue
            t0=time.time(); out={'i':i}
            for side,M in (('t',B[i]),('d',B[i].T)):
                A=18*np.eye(27,dtype=np.int64)+5-M.T@M
                r=qv.check(A,12,3); out[side]=dict(Q_fail=[p for p,c in r['cpair'].items() if c==-1],**crit(A))
            out['sec']=round(time.time()-t0,2); f.write(json.dumps(out)+'\n'); f.flush()
    print(k,'done',flush=True)
