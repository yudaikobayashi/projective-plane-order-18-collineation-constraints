# c15Q: layer-1 rational condition (Q1): 3*A1 ~_Q (Lambda_Y)^t, A1 = 18I+15J - Bbar^T Bbar (9x9).
import sys, math, numpy as np, sympy as sp
from fractions import Fraction as Fr
sys.path.insert(0, '../o5Ainv')
from hasse import hasse, pdiag          # p-adic diagonalisation, hasse.py convention
from genus import det_int
TYPES=[(0,0),(0,1),(0,2),(1,0),(1,1),(1,2),(2,0)]   # (T,O) = (#2s, #1s) per 3x3 block, index = est4 TY code
def bbar_from_ty(ty):
    ty=np.asarray(ty); T=np.vectorize(lambda c: TYPES[c][0])(ty); O=np.vectorize(lambda c: TYPES[c][1])(ty)
    return 2*T+O
def lam_t_basis():
    """Lambda_Y^t for case C: coords (a; b_{k,s}) k=1..4, s=0..2, constraint sum_s b_ks = 3a; Gram 3*I_13 on orbit coords."""
    V=np.zeros((13,9),int); V[0,0]=1
    for k in range(4): V[1+3*k+2,0]=3
    for k in range(4):
        for s in range(2):
            c=1+2*k+s; V[1+3*k+s,c]=1; V[1+3*k+2,c]=-1
    return V
V=lam_t_basis(); GT=3*V.T@V                     # Gram of Lambda^t (9x9)
DT=det_int(GT)
TARGET=3*GT                                    # A1 ~_Q 3*Gram(Lambda^t)  (since 3A1 ~ GT  <=> A1 ~ 3 GT)
DTARGET=det_int(TARGET)
def sqfree(n):
    n=int(n); s=1 if n>0 else -1; n=abs(n); f=sp.factorint(n); out=s
    for p,e in f.items():
        if e%2: out*=p
    return out
CT={}
def ct(p):
    if p not in CT: CT[p]=hasse(TARGET,p)
    return CT[p]
def A1_of(Bb, side='t'):
    M=Bb.T@Bb if side=='t' else Bb@Bb.T
    return 18*np.eye(9,dtype=np.int64)+15-M
def q1(Bb, side='t'):
    """returns (status, info). status: 'sing' (det A1=0), 'det' (det class / index fails), 'hasse' (some c_p fails), 'ok'."""
    A1=A1_of(Bb,side); d=det_int(A1)
    if d==0: return 'sing', {}
    if d<0: return 'det', {'d':d}
    q=Fr(3**9*d, DT)                       # = index^2 of span{Y^T u_j} in Lambda^t
    if q.denominator!=1 or math.isqrt(q.numerator)**2!=q.numerator: return 'det', {'d':d}
    P=sorted((set(sp.factorint(abs(d)).keys())|{3,13})-{2})
    bad=[p for p in P if p!=2 and hasse(A1,p)!=ct(p)]
    if bad: return 'hasse', {'d':d,'bad':bad}
    return 'ok', {'d':d}
