# wild: cheap parameter checks (n = 2, 6, 10, 18 and twins)
from fractions import Fraction as F
def etf(n):
    v=n*n+n+1; r=n+1; N=v*(r+1); d=v
    a2=F(N-d, d*(N-1)); inv=1/a2
    # Seidel eigenvalues
    r1=(F(N,d)-1)/a2**F(1,1)  # placeholder
    import math
    inva=math.isqrt(int(inv)); assert inva*inva==inv
    rho1=(F(N,d)-1)*inva; rho2=-inva
    k=-(rho1+1)*(rho2+1)/2; mu=k/2; lam=(3*k-N)/2
    ok=k*(k-lam-1)==(N-2-k)*mu
    gerzon = N<=d*(d+1)//2 and N<=(N-d)*(N-d+1)//2
    return dict(n=n,N=N,d=d,inv_alpha=inva,srg=(N-1,k,lam,mu),feasible=ok,gerzon=gerzon,cube=(N-1)==(n+1)**3)
for n in (2,6,10,18): print(etf(n))
# Type II equivariant Construction A: weight p*a+b; signature (f,c) need f-c = 0 mod 8 if p=3 mod 4, else length c+f = 0 mod 8
for p,c,f in ((5,66,14),(7,49,1),(19,18,2),(3,108,20)):
    if p%4==3: print(p,'f-c mod 8 =',(f-c)%8)
    else: print(p,'c+f mod 8 =',(c+f)%8)
# ordered quadrangles: N(N-1)(N-n-1)(n-1)^2 ; generated subplanes Fano(168), PG(2,3)(5616)
n=18;N=343;Q=N*(N-1)*(N-n-1)*(n-1)**2
for p in (5,7,19): print('quad mod',p,Q%p, 'Q-5616 mod 5' if p==5 else '', (Q-5616)%5 if p==5 else '')
