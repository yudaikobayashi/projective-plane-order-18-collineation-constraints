# Toy: n=6, p=7 antiflag analogue. Search 5x5 nonneg int K, rows/cols sum 6, K K^T = 6(I+J), K^T K = 6(I+J).
import itertools, sys
n=int(sys.argv[1]) if len(sys.argv)>1 else 6
m=n-1
rows=[r for r in itertools.product(range(n+1),repeat=m) if sum(r)==n and sum(x*x for x in r)==2*n]
print("row types",len(rows))
sols=[]
def rec(K):
    if len(K)==m:
        cols=list(zip(*K))
        if all(sum(c)==n for c in cols) and all(sum(a*b for a,b in zip(cols[i],cols[j]))==(2*n if i==j else n) for i in range(m) for j in range(m)):
            sols.append([tuple(r) for r in K])
        return
    for r in rows:
        if K and r<K[-1]: continue
        if all(sum(a*b for a,b in zip(r,q))==n for q in K):
            # column partial sums
            if all(sum(q[c] for q in K)+r[c]<=n for c in range(m)):
                rec(K+[r])
rec([])
print("K found",len(sols))
for s in sols[:5]: print(s)
