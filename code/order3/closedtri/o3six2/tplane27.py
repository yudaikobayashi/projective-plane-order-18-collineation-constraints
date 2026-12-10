"""Closed triples of the STD_3[27;9] of a translation tau_w (order-3 elation, axis l_inf, centre W) in
translation planes of order 27 (Desarguesian, Andre, generalized twisted field).  Generic STD-level test:
(i,j,k) closed <=> the triple-partitions pi_ij, pi_ik coincide.  Also checks the STD axioms."""
import itertools, sys
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
# GF(27) = F3[t]/(t^3 - t + 1)  (t^3 = t - 1, t primitive), elements as tuples (a0,a1,a2)
E = list(itertools.product(range(3), repeat=3))
def mul(a, b):
    c = [0]*5
    for i in range(3):
        for j in range(3): c[i+j] += a[i]*b[j]
    for d in (4, 3):  # t^d = t^{d-2} + t^{d-3}
        c[d-2] += c[d]; c[d-3] -= c[d]; c[d] = 0
    return tuple(x % 3 for x in c[:3])
idx = {e: k for k, e in enumerate(E)}
M = [[idx[mul(a, b)] for b in E] for a in E]
A = [[idx[tuple((x+y) % 3 for x, y in zip(a, b))] for b in E] for a in E]
def pw(a, e):
    r = idx[(1,0,0)]
    for _ in range(e): r = M[r][a]
    return r
assert len({pw(idx[(0,1,0)], e) for e in range(26)}) == 26  # t primitive
neg = [idx[tuple((-x) % 3 for x in e)] for e in E]
def spread(kind):
    comps = [[(0, y) for y in range(27)]]  # x = 0  (W)
    for m in range(27):
        if kind == "des": f = lambda x: M[x][m]
        elif kind == "andre":
            Nm = pw(m, 13) if m else None   # norm to GF(3): +-1
            f = (lambda x: M[pw(x, 3)][m]) if (m and Nm != idx[(1,0,0)]) else (lambda x: M[x][m])
        elif kind == "gtf":  # x o m = x m - c x^3 m^9, c a nonsquare
            c = pw(idx[(0,1,0)], 1)
            f = lambda x: A[M[x][m]][neg[M[c][M[pw(x,3)][pw(m,9)]]]]
        comps.append([(x, f(x)) for x in range(27)])
    S = [frozenset(C) for C in comps]
    pts = set()
    for C in S: pts |= C - {(0, 0)}
    assert len(pts) == 728, (kind, len(pts))  # spread: components partition nonzero vectors
    for C in S:  # additive closure
        assert all((A[a[0]][b[0]], A[a[1]][b[1]]) in C for a in C for b in C)
    return S
def add(u, v): return (A[u[0]][v[0]], A[u[1]][v[1]])
def run(kind):
    S = spread(kind); W = S[0]; res = []
    for w in sorted(W - {(0, 0)})[:2]:   # two order-3 translation groups with centre W (enough for a test)
        w2 = add(w, w)
        orb = {}
        for v in itertools.product(range(27), repeat=2):
            o = frozenset({v, add(v, w), add(v, w2)}); orb[v] = o
        # block classes = components U != W; blocks = orbits of lines a+U
        cls = []
        for U in S[1:]:
            seen = set(); bl = []
            for a in itertools.product(range(27), repeat=2):
                line = frozenset(add(a, u) for u in U)
                key = frozenset(frozenset(add(p, w) for p in line) for _ in [0]) # placeholder
                if line in seen: continue
                trio = [line, frozenset(add(p, w) for p in line), frozenset(add(p, w2) for p in line)]
                for l in trio: seen.add(l)
                bl.append(frozenset(orb[p] for p in line))
            assert len(bl) == 9
            cls.append(bl)
        # STD check on a sample + partitions
        def part(i, j): return frozenset(frozenset(X & Y) for X in cls[i] for Y in cls[j])
        P = {}
        for i, j in itertools.combinations(range(27), 2):
            for X in cls[i]:
                for Y in cls[j]: assert len(X & Y) == 3
            P[(i, j)] = part(i, j)
        closed = sum(1 for i, j, k in itertools.combinations(range(27), 3) if P[(i, j)] == P[(i, k)])
        # largest class of components sharing one partition (= one point d of V/<w>)
        res.append(closed)
    print(f"{kind}: closed block-class triples for 2 choices of w: {res}", flush=True)
for kind in ("des", "andre", "gtf"): run(kind)
