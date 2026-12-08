# c15Q exact layer-1 test ("orbit quotient", OQ): Y^T u_j = (1 on l0 ; b_k(j) on coordinate orbit k), b_k(j) in C = compositions of 3 into 3 parts.
# Need tuples (b_1..b_4)(j) in C^4 with  1 + sum_k <b_k(i), b_k(j)> = A1_ij  (A1 = 18I+15J-Bbar^T Bbar)  and  sum_j b_k(j) = (9,9,9) (complete)
# / <= 9 (partial set of words).
import itertools, numpy as np
C=[c for c in itertools.product(range(4),repeat=3) if sum(c)==3]          # 10 compositions
P=np.array([sum((list(C[x]) for x in t),[]) for t in itertools.product(range(10),repeat=4)],dtype=np.int64)  # 10^4 x 12
NORM=(P*P).sum(1)
def tuple_key(row):
    b=row.reshape(4,3); return tuple(sorted(tuple(sorted(bk,reverse=True)) for bk in b))
FIRST={}
for x in range(len(P)):
    FIRST.setdefault(NORM[x],{}).setdefault(tuple_key(P[x]),x)
FIRST={k:np.array(sorted(v.values())) for k,v in FIRST.items()}
BYNORM={k:np.nonzero(NORM==k)[0] for k in set(NORM.tolist())}
EMPTY=np.zeros(0,np.int64)
def solve(A1, balance=True, complete=None, limit=None, count_all=False):
    """feasibility of OQ for the k x k matrix A1 (k words). returns (#solutions found, nodes).
    complete: require column sums == 9 (default: k == 9). balance: require partial sums <= 9."""
    A1=np.asarray(A1); n=len(A1); G=A1-1; d=np.diag(G)
    if complete is None: complete=(n==9)
    cand=[BYNORM.get(int(d[j]),EMPTY) for j in range(n)]
    if any(len(c)==0 for c in cand): return 0,0
    order=sorted(range(n),key=lambda j:len(cand[j]))
    found=0; nodes=0; chosen=[None]*n
    def rec(t, alive, S):
        nonlocal found, nodes
        nodes+=1
        if limit and nodes>limit: raise TimeoutError
        if t==n:
            if complete and not (S==9).all(): return False
            found+=1; return not count_all
        j=order[t]; c=FIRST[int(d[j])] if t==0 else alive[j]
        for x in c:
            S2=S+P[x]
            if balance and (S2>9).any(): continue
            chosen[j]=x; new={}; ok=True
            for s in range(t+1,n):
                jj=order[s]; cc=alive[jj]; cc=cc[(P[cc]@P[x])==G[j,jj]]
                if len(cc)==0: ok=False; break
                new[jj]=cc
            if not ok: continue
            if rec(t+1, new, S2): return True
        return False
    rec(0,{j:cand[j] for j in range(n)},np.zeros(12,np.int64))
    return found, nodes
# pair table: (norm-1 of word a, norm-1 of word b, required inner product) feasible?
PAIR={}
def pair_ok(da,db,ip):
    key=(da,db,ip)
    if key not in PAIR:
        a=BYNORM.get(da,EMPTY); b=BYNORM.get(db,EMPTY)
        PAIR[key]=bool(len(a) and len(b) and ((P[a]@P[b].T)==ip).any())
    return PAIR[key]
