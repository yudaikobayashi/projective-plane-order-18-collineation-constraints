# Exact Farkas certificate for W=56 in coarse.py (partition 13|1|66).
# Hypothesis H(56): every sigma-invariant codeword of weight <= 56 or >= 288 lies in span(pi0-lines) or its
# complement coset. Linear MacWilliams leaves 3 free parameters y; nonnegativity is G y >= h.
# A certificate is lambda >= 0 (rational) with G^T lambda = 0 and h^T lambda > 0, contradiction.
#   python cert56.py          -> compute certificate, write certificate56.txt, verify it
#   python cert56.py check    -> re-derive G,h and verify certificate56.txt only (no LP solver used)
import sys, numpy as np
from fractions import Fraction
from scipy.optimize import linprog
import flint
from coarse import types, w, cpl, rep, low, N, nf, no, half
from lpcore import solve_param
Q = flint.fmpq
W = 56

def system():
    fixed = {}
    for t in types:
        m = min(w(t), N - w(t))
        if m == 0: fixed[t] = 1
        elif m < 20: fixed[t] = 0
        elif m <= W: fixed[t] = low[t]
    unk, free, expr = solve_param(types, (nf, 1, no), half, fixed, rep)
    G = []; h = []
    for j, u in enumerate(unk):
        c0, co = expr[j]
        G.append(co); h.append(Q(low.get(u, 0)) - c0)   # count of u >= span count (>= 0)
    return unk, G, h

def verify(unk, G, h, cert):
    nfr = len(G[0])
    lam = {}
    for u, l in cert:
        assert u in unk and l > 0
        lam[unk.index(u)] = l
    for c in range(nfr):
        assert sum((l * G[i][c] for i, l in lam.items()), Q(0)) == 0
    s = sum((l * h[i] for i, l in lam.items()), Q(0))
    assert s > 0
    return s

def compute(unk, G, h):
    nfr = len(G[0])
    Gf = np.array([[float(x) for x in r] for r in G]); hf = np.array([float(x) for x in h])
    sc = np.maximum(np.abs(Gf).max(axis=1), 1.0)
    res = linprog(-hf / sc, A_eq=(Gf / sc[:, None]).T, b_eq=np.zeros(nfr), bounds=[(0, 1)] * len(G), method='highs')
    I = [i for i in range(len(G)) if res.x[i] > 1e-9]
    # exact: kernel of G_I^T (one-dimensional expected)
    A = flint.fmpq_mat(nfr, len(I), [G[i][k] for k in range(nfr) for i in I])
    R, rk = A.rref()
    piv = [next(j for j in range(len(I)) if R[r, j] != 0) for r in range(rk)]
    fr = [j for j in range(len(I)) if j not in piv]
    lamI = [None] * len(I)
    for j in fr:
        f = Fraction(res.x[I[j]] / sc[I[j]]).limit_denominator(10**12); lamI[j] = Q(f.numerator, f.denominator)
    for r, j in enumerate(piv):
        lamI[j] = -sum((R[r, f] * lamI[f] for f in fr), Q(0))
    return [(unk[I[k]], lamI[k]) for k in range(len(I))]

if __name__ == "__main__":
    unk, G, h = system()
    print(f"W={W}: {len(unk)} unknown types, {len(G[0])} free parameters")
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        cert = []
        for line in open("certificate56.txt"):
            if line.startswith("#") or not line.strip(): continue
            a, e, b, l = line.split()
            cert.append(((int(a), int(e), int(b)), Q(l)))
    else:
        cert = compute(unk, G, h)
        with open("certificate56.txt", "w") as f:
            f.write("# Farkas certificate for H(56): type (a e b) of the unknown class representative, multiplier lambda\n")
            f.write("# sum lambda * (count(type) - span count) over these rows: linear part 0, constant part < 0\n")
            for u, l in cert: f.write(f"{u[0]} {u[1]} {u[2]} {l}\n")
    s = verify(unk, G, h, cert)
    print("certificate rows:", [(u, w(u), str(l)) for u, l in cert])
    print("verified exactly: G^T lambda = 0, lambda > 0, h.lambda =", s, "> 0  => H(56) infeasible")
