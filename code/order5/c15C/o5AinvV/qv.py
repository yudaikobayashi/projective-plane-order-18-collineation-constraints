# o5AinvV: independent check of (Q): A (+) 3(I+J)_12 ~_Q I_39.
# Exact LDL^T over Q, Hilbert symbols, Hasse invariant c_p = prod_{i<j} (a_i,a_j)_p.
import sys, json, random
from fractions import Fraction as Fr
import numpy as np
import sympy

def ldl_diag(M):
    n = len(M); A = [[Fr(int(x)) for x in row] for row in M]; d = []
    for k in range(n):
        p = A[k][k]
        assert p != 0, "zero pivot (not PD?)"
        d.append(p)
        for i in range(k+1, n):
            f = A[i][k] / p
            if f:
                for j in range(k+1, n):
                    A[i][j] -= f * A[k][j]
    return d

def sqint(q):  # rational -> integer in same square class
    return q.numerator * q.denominator

def vp(a, p):
    v = 0
    while a % p == 0: a //= p; v += 1
    return v, a

def leg(u, p):
    r = pow(u % p, (p-1)//2, p); return 1 if r == 1 else -1

def hilb(a, b, p):
    a, b = int(a), int(b)
    if p == 'inf': return -1 if (a < 0 and b < 0) else 1
    al, u = vp(a, p); be, w = vp(b, p)
    if p != 2:
        s = (-1) ** (al*be*((p-1)//2) % 2)
        return s * leg(u, p)**(be % 2) * leg(w, p)**(al % 2)
    eps = lambda x: ((x-1)//2) % 2
    om = lambda x: ((x*x-1)//8) % 2
    u8, w8 = u % 8, w % 8
    e = eps(u8)*eps(w8) + al*om(w8) + be*om(u8)
    return (-1) ** (e % 2)

def hasse(diag, p):
    c = 1
    for i in range(len(diag)):
        for j in range(i+1, len(diag)):
            c *= hilb(diag[i], diag[j], p)
    return c

# sanity of Hilbert symbols
assert hilb(-1, -1, 2) == -1 and hilb(2, 3, 3) == -1 and hilb(3, 3, 3) == -1 and hilb(5, 5, 5) == 1
assert hilb(2, 5, 5) == -1 and hilb(3, 7, 2) == -1 and hilb(3, 5, 2) == 1 and hilb(2, 3, 2) == -1 and hilb(-1, 3, 3) == -1 and hilb(7, 7, 7) == -1

def check(A, k, blk):
    """A: Gram of rows of Y (word x (coord,symbol)), K-part Gram = blk*(I+J)_k. Compare with I_N."""
    G = blk * (np.eye(k, dtype=int) + np.ones((k, k), dtype=int))
    dA = [sqint(x) for x in ldl_diag(A)]
    dG = [sqint(x) for x in ldl_diag(G)]
    N = len(A) + k
    detA = sympy.Matrix(A.tolist()).det()
    detG = blk**k * (k+1)
    tot = detA * detG
    sq = sympy.sqrt(tot); detok = sq.is_integer
    primes = sorted(set([2] + list(sympy.factorint(abs(int(tot))).keys())))
    res = {}
    for p in primes + ['inf']:
        c = hasse(dA + dG, p)
        res[p] = c
    # also the Hasse of A alone and the product formula check
    cA = {p: hasse(dA, p) for p in primes + ['inf']}
    pf = 1
    for p in res: pf *= res[p]
    return dict(detA=int(detA), det_ok=bool(detok), cpair=res, cA=cA, prodformula=pf)

def fmt(r):
    bad = [p for p, c in r['cpair'].items() if c == -1]
    badA = [p for p, c in r['cA'].items() if c == -1]
    return f"det_ok={r['det_ok']} detA={sympy.factorint(r['detA'])} fail(A+G vs I)={bad} c_p(A)=-1 at {badA} prod={r['prodformula']}"

def mkB_s1(ps, N=27):
    B = np.zeros((N, N), int)
    for i, p in enumerate(ps):
        for k in range(9):
            X = i+3*k; B[X, X] += 1; B[X, (X+1) % N] += 1
            B[X, (p[0]+3*k) % N] += 2; B[X, (p[1]+3*k) % N] += 2
    return B

def Y_from_F(F, nsym):
    W, L = F.shape; Y = np.zeros((W, L*nsym), int)
    for w in range(W):
        for l in range(L): Y[w, l*nsym + F[w, l]] = 1
    return Y

def Kbasis(L, nsym):
    V = np.zeros((L-1, L*nsym), int)
    for c in range(L-1):
        V[c, c*nsym:(c+1)*nsym] = 1; V[c, (L-1)*nsym:L*nsym] = -1
    return V

if __name__ == '__main__':
    base = '../'
    I27, J27 = np.eye(27, dtype=int), np.ones((27, 27), dtype=int)
    which = sys.argv[1]
    if which == 'K':
        V = Kbasis(13, 3); print('Gram K == 3(I+J):', (V @ V.T == 3*(np.eye(12, dtype=int)+1)).all())
        for f in ['z9z3B/ctrlF1.npy', 'z9z3B/ctrlF2.npy']:
            Y = Y_from_F(np.load(base+f), 3)
            print(f, 'YV=0:', (Y @ V.T == 0).all(), 'rank Y', np.linalg.matrix_rank(Y), 'row sums per block', set((Y.reshape(27, 13, 3).sum(2)).ravel()))
    if which == 'ctrl':
        for f in ['z9z3B/ctrlF1.npy', 'z9z3B/ctrlF2.npy']:
            Y = Y_from_F(np.load(base+f), 3); print(f, fmt(check(Y @ Y.T, 12, 3)))
        rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
        for t in range(3):
            F = np.zeros((27, 13), int)
            for l in range(13):
                col = [0]*9+[1]*9+[2]*9; rng.shuffle(col); F[:, l] = col
            Y = Y_from_F(F, 3); A = Y @ Y.T
            if np.linalg.matrix_rank(A) < 27: print('singular'); continue
            print('randF', t, fmt(check(A, 12, 3)))
        # twin: PG(2,8), Frobenius order 3, 8 words x 7 coords x 2 symbols
        F = np.load(base+'twinA/twin_8_3_F.npy'); Bt = np.load(base+'twinA/twin_8_3_B.npy')
        Y = Y_from_F(F, 2); A = Y @ Y.T
        print('twin A == 8I+3J-BtB:', (A == 8*np.eye(8, dtype=int)+3-Bt.T@Bt).all(), ' == 8I+3J-BBt:', (A == 8*np.eye(8, dtype=int)+3-Bt@Bt.T).all())
        V = Kbasis(7, 2); print('twin YV=0', (Y @ V.T == 0).all(), 'rank Y', np.linalg.matrix_rank(Y))
        print('twin', fmt(check(A, 6, 2)))
    if which == 'z9z3':
        for k in range(4):
            B = np.load(base+f'z9z3/B_cls{k}.npy')
            for side, M in (('t', B.T @ B), ('d', B @ B.T)):
                A = 18*I27 + 5*J27 - M
                print(f'cls{k} {side}', fmt(check(A, 12, 3)), flush=True)
    if which == 's1':
        good = json.load(open(base+'s1cyc/z9good.json'))
        idx = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else range(len(good))
        for n in idx:
            B = mkB_s1(good[n])
            out = []
            for side, M in (('t', B.T @ B), ('d', B @ B.T)):
                A = 18*I27 + 5*J27 - M
                r = check(A, 12, 3)
                out.append(f"{side}: det_ok={r['det_ok']} fail={[p for p,c in r['cpair'].items() if c==-1]}")
            print(f's1 #{n}', ' | '.join(out), flush=True)
