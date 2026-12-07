import itertools
p=3
def mul(A,B): return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(3))%p for j in range(3)) for i in range(3))
def det(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))%p
I=((1,0,0),(0,1,0),(0,0,1))
# PGL(3,3)=SL(3,3) (gcd(3,2)=1, scalars of det 1 only identity)
G=[]
for e in itertools.product(range(3),repeat=9):
    M=(e[0:3],e[3:6],e[6:9])
    if det(M)==1: G.append(M)
print("|SL(3,3)|=",len(G))
def order(M):
    X=M;k=1
    while X!=I: X=mul(X,M);k+=1
    return k
from collections import Counter
print("element orders:",sorted(Counter(order(M) for M in G).items()))
# C9xC3: quotients by order-3 subgroups
els=[(a,b) for a in range(9) for b in range(3)]
o3=[g for g in els if g!=(0,0) and ((3*g[0])%9,(3*g[1])%3)==(0,0)]
subs={frozenset([(0,0),g,((2*g[0])%9,(2*g[1])%3)]) for g in o3}
mho={((3*a)%9,(3*b)%3) for a,b in els}
for S in subs:
    # exponent of quotient: max order of g mod S
    def ordq(g):
        k=1;x=g
        while x not in S: x=((x[0]+g[0])%9,(x[1]+g[1])%3);k+=1
        return k
    print(sorted(S), "is mho1" if S==frozenset(mho) else "", "quotient exponent", max(ordq(g) for g in els))
