# stage-4 screen for uniq_<k>.npy: per side det A (A = 18I+5-G), Delta3, c2, H4, 9|i; spectrum key. Bareiss in Python ints.
# Delta3 exactly as c15Q/final2.py (mpmath dps 80, checked det = d1*D3^2), D3norm_fail via o5Ainv/hasse.hil.
# writes s4_<k>.jsonl (one line per B, resumable: skips indices already written)
import sys, os, json, numpy as np, sympy, mpmath as mp
sys.dont_write_bytecode=True
from fractions import Fraction
sys.path.insert(0,'../o5Ainv'); from hasse import hil
mp.mp.dps=80
def delta3(A):
    w=mp.exp(2j*mp.pi/3)
    M=mp.matrix([[sum(int(A[3*i,3*j+d])*w**d for d in range(3)) for j in range(9)] for i in range(9)])
    d=mp.det(M); D=int(mp.nint(d.real)); assert abs(d.imag)<1e-30 and abs(d.real-D)<1e-30; return D
sys.path.insert(0,'..'); import _prio; _prio.below_normal()
def bareiss(M):
    M=[list(map(int,r)) for r in M]; n=len(M); sign=1; prev=1
    for k in range(n-1):
        if M[k][k]==0:
            for i in range(k+1,n):
                if M[i][k]: M[k],M[i]=M[i],M[k]; sign=-sign; break
            else: return 0
        for i in range(k+1,n):
            for j in range(k+1,n): M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])//prev
        prev=M[k][k]
    return sign*M[n-1][n-1]
def v3(x):
    v=0
    while x%3==0: x//=3; v+=1
    return v
import math
def side(G):
    A=18*np.eye(27,dtype=np.int64)+5-G
    a=5-(G-np.diag(np.diag(G))); np.fill_diagonal(a,0); c2=int((a*(a-1)//2).sum(1).max())
    det=bareiss(A); A1=np.array([[A[3*i,3*j:3*j+3].sum() for j in range(9)] for i in range(9)]); d1=bareiss(A1)
    D3=delta3(A); assert det==d1*D3*D3
    nf=[p for p in sorted(set(sympy.factorint(abs(D3)))|{3}) if p!=2 and hil(Fraction(D3),Fraction(-3),p)==-1] if D3 else 'D3=0'
    h4=None; i9=None
    if det:
        q,r=divmod(det,3**12*13); h4=(r==0 and q>0 and math.isqrt(q)**2==q); i9=v3(det)>=16
    ev=np.round(np.linalg.eigvalsh(G.astype(float)),6)
    return dict(det=det,d1=d1,D3=D3,D3norm_fail=nf,c2=c2,H4=h4,i9=i9,spec=hash(ev.tobytes()))
for k in map(int,sys.argv[1:]):
    B=np.load(f'uniq_{k}.npy').astype(np.int64); fn=f's4_{k}.jsonl'
    done=sum(1 for _ in open(fn)) if os.path.exists(fn) else 0
    with open(fn,'a') as f:
        for q in range(done,len(B)):
            b=B[q]; r={'i':q,'t':side(b.T@b),'d':side(b@b.T)}
            f.write(json.dumps(r)+'\n'); f.flush()
    print(k,'done',flush=True)
