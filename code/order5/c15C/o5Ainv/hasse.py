# rational class of A vs Lambda_Y: Hasse invariants c_p at odd p | det (p-adic diagonalisation, no factoring).
# A = Gram of a finite-index sublattice M of Lambda_Y => A ~_Q Lambda_Y. det classes agree (H4); c_inf = 1; c_2 then by product formula.
import json, numpy as np, sys
from fractions import Fraction as Fr
from genus import LambdaY, Amat, mkB, vp
def pdiag(A, p):
    M = [[Fr(int(x)) for x in row] for row in A]; n = len(M); idx = list(range(n)); out = []
    while idx:
        best = None
        for a in idx:
            for b in idx:
                v = vp(M[a][b], p)
                if best is None or v < best[0]: best = (v, a, b)
        v, a, b = best
        if a != b:
            if vp(M[a][a], p) == v: b = a
            elif vp(M[b][b], p) == v: a = b
            else:
                for t in range(n): M[a][t] += M[b][t]
                for t in range(n): M[t][a] += M[t][b]
        d = M[a][a]; r = [M[a][t] for t in range(n)]
        for s in idx:
            if s != a and r[s] != 0:
                f = r[s] / d
                for t in idx: M[s][t] -= f * r[t]
        idx.remove(a); out.append(d)
    return out
def leg(x, p):
    x = Fr(x); u = x.numerator * pow(x.denominator, -1, p) % p
    return 1 if pow(u, (p - 1) // 2, p) == 1 else -1
def hil(a, b, p):
    al, be = vp(a, p), vp(b, p); u, w = Fr(a) / Fr(p) ** al, Fr(b) / Fr(p) ** be
    return (-1) ** (al * be * ((p - 1) // 2) % 2) * leg(u, p) ** be * leg(w, p) ** al
def hasse(A, p):
    d = pdiag(A, p); c = 1
    for i in range(len(d)):
        for j in range(i + 1, len(d)): c *= hil(d[i], d[j], p)
    return c
PR = [3, 13, 5, 7, 17, 19, 89, 139, 773]
def inv(A): return tuple(hasse(A, p) for p in PR)
if __name__ == '__main__':
    print('primes', PR); print('LambdaY', inv(LambdaY()), flush=True)
    for f in ['ctrlF1', 'ctrlF2']:
        F = np.load(f'../z9z3B/{f}.npy'); print(f, inv((F[:, None, :] == F[None, :, :]).sum(2)), flush=True)
    for c in range(4):
        B = np.load(f'../z9z3/B_cls{c}.npy'); print('cls', c, inv(Amat(B)), inv(Amat(B.T)), flush=True)
    P = json.load(open('../brank/z9good.json'))
    for k in range(len(P)):
        B = mkB(P[k]); print('s1cyc', k, inv(Amat(B)), inv(Amat(B.T)), flush=True)
