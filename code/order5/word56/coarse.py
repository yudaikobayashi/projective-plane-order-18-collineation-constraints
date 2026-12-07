# coarse partition (13|1|66): N_t = span_t for w<=W (non-span count 0) + nonnegativity, exact Farkas.
import sys
from lpcore import *
from collections import Counter
nf,no,half=13,66,40; N=344
types=[(a,e,b) for a in range(nf+1) for e in range(2) for b in range(no+1) if (a+e+5*b)%4==0]
w=lambda t:t[0]+t[1]+5*t[2]; cpl=lambda t:(nf-t[0],1-t[1],no-t[2])
rep={t:min(t,cpl(t)) for t in types}
span=Counter()
for S in range(1<<13):
    v=set();k=0
    for j in range(13):
        if S>>j&1: v^=LINES[j];k+=1
    span[(len(v),k%2,3*k)]+=1
low={t:span[t]+span[cpl(t)] for t in types}
def run(W,extra=None,hyp=None):
    fixed={}
    for t in types:
        m=min(w(t),N-w(t))
        if m==0: fixed[t]=1
        elif m<20: fixed[t]=0
        elif m==20 and hyp is not None:
            fixed[t]=low[t]+(hyp if rep[t]==rep[(0,0,4)] else 0)
        elif W is not None and m<=W and (m>20 or hyp is None): fixed[t]=low[t]
    if extra: fixed.update(extra)
    r=solve_param(types,(nf,1,no),half,fixed,rep)
    if r is None: return 'INCONSISTENT(linear)',None
    unk,free,expr=r
    st,info=lp_check(unk,free,expr,{u:low[u] for u in unk})
    return f'{st} free={len(free)}',info
if __name__=="__main__":
    for W in [int(x) for x in sys.argv[1:]]:
        st,info=run(W)
        print(W,st,(info if isinstance(info,list) else ''),flush=True)
