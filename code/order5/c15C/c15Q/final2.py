# step 4: B that survive layers 1-3 + PSD (cq/l3/res_*.npy): H4, (Q) (o5AinvV/qv.py), Delta3 norm condition, 9 | i, c2 <= 195, both sides.
import sys, glob, json, numpy as np, sympy, mpmath as mp
from fractions import Fraction
sys.path.insert(0,'../o5AinvV'); sys.path.insert(0,'../c15K')
sys.argv=[sys.argv[0]]
import qv
from lib import invariants
sys.path.insert(0,"../o5Ainv"); from hasse import hil
mp.mp.dps=80
I27=np.eye(27,dtype=np.int64)
def delta3(A):
    w=mp.exp(2j*mp.pi/3)
    M=mp.matrix([[sum(int(A[3*i,3*j+d])*w**d for d in range(3)) for j in range(9)] for i in range(9)])
    d=mp.det(M); D=int(mp.nint(d.real)); assert abs(d.imag)<1e-30 and abs(d.real-D)<1e-30; return D
def v3(x):
    v=0
    while x%3==0: x//=3; v+=1
    return v
Bs=[]
for f in sorted(glob.glob('cq/l3/res_*.npy')):
    for ii,B in enumerate(np.load(f)): Bs.append((f,ii,B.astype(np.int64)))
print('B after PSD:',len(Bs),flush=True)
summary=[]
for f,ii,B in Bs:
    out={'file':f,'idx':ii}; alive=True
    for side,M in (('t',B),('d',B.T)):
        G=M.T@M; A=18*I27+5-G
        a=5-(G-np.diag(np.diag(G))); np.fill_diagonal(a,0); c2=int((a*(a-1)//2).sum(1).max())
        det=int(sympy.Matrix(A.tolist()).det())
        A1=np.array([[A[3*i,3*j:3*j+3].sum() for j in range(9)] for i in range(9)])
        D3=delta3(A); d1=int(sympy.Matrix(A1.tolist()).det())
        assert det==d1*D3*D3
        s={'c2':c2,'det':str(sympy.factorint(det)) if det else '0','D3':str(sympy.factorint(D3)) if D3 else '0'}
        if det==0: s['H4']='singular'
        else:
            q=sympy.Rational(det,3**12*13); import math; s['H4']=bool(q.q==1 and q.p>0 and math.isqrt(int(q.p))**2==int(q.p))
            s['9|i']=v3(det)>=16
            r=qv.check(A,12,3); s['Q_fail']=[p for p,c in r['cpair'].items() if c==-1]
            s['D3norm_fail']=[p for p in sorted(set(sympy.factorint(abs(D3)))|{3}) if p!=2 and hil(Fraction(D3),Fraction(-3),p)==-1] if D3 else 'D3=0'
            if not (s['H4'] and s['9|i'] and not s['Q_fail'] and not s['D3norm_fail'] and c2<=195): alive=False
        out[side]=s
    out['alive']=alive; summary.append(out); print(json.dumps(out),flush=True)
print('alive after H4/(Q)/Delta3/9|i/c2:',sum(o['alive'] for o in summary),'of',len(summary))
json.dump(summary,open('final2.json','w'),indent=1)
