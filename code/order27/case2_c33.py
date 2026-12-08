"""C3^3 acting on a plane of order 18 with NO elation (case 2), fixing a flag (Q,l).
Enumerate P-sets A (points of l minus Q) and B (lines through Q minus l), faithful,
and record the first condition that kills each (A,B) pair.  Single thread, seconds.
Conditions (paper: Lemma flagtab, Burnside, eq:local-type count):
 T : f_A(H) in {0,3,6,12} for every subgroup H of order 3 (18 excluded: faithful)
 P : (f_A,f_B) in {(3,3),(k,k) k=0,6,12,(6,0),(12,0),(0,6),(0,12)}
 BX: Burnside for P and for every order-9 M on X (324 pts off l) and X* (dual)
 L : local count at every a in A (lines through a) and m in B, with centres of
     type (c) elements = P-fixed points of A (choose), axes of type (d) = fixed lines of B.
"""
import itertools
from collections import Counter

V = [v for v in itertools.product(range(3), repeat=3)]
nz = [v for v in V if any(v)]
def norm(v):
    for x in v:
        if x: return tuple((y * (1 if x == 1 else 2)) % 3 for y in v)
H3 = sorted({norm(v) for v in nz})            # 13 subgroups of order 3 (by generator)
def span(gens):
    S = {(0, 0, 0)}
    for g in gens:
        S = {tuple((s[i] + k * g[i]) % 3 for i in range(3)) for s in S for k in range(3)}
    return frozenset(S)
Hs = [span([h]) for h in H3]
M9 = sorted({span([a, b]) for a in H3 for b in H3 if a != b}, key=sorted)  # 13
PP = frozenset(V)

# orbit types: stabilizer X (frozenset), length 27/|X| in {1,3,9}
otypes = [(PP, 1)] + [(M, 3) for M in M9] + [(H, 9) for H in Hs]

def structures():
    res = []
    def rec(i, rem, chosen):
        if rem == 0:
            res.append(tuple(chosen)); return
        if i == len(otypes): return
        X, L = otypes[i]
        c = 0
        while c * L <= rem:
            rec(i + 1, rem - c * L, chosen + [i] * c)
            c += 1
    rec(0, 18, [])
    return res

def fvec(ch):
    f = []
    for h in Hs:
        f.append(sum(otypes[i][1] for i in ch if h <= otypes[i][0]))
    return tuple(f)

def faithful(ch):
    inter = PP
    for i in ch: inter = inter & otypes[i][0]
    return len(inter) == 1

S = [ch for ch in structures() if faithful(ch)]
good = [ch for ch in S if all(x in (0, 3, 6, 12) for x in fvec(ch))]
print("faithful P-sets:", len(S), " with f_A in {0,3,6,12}:", len(good))
ALLOWED = {(3, 3), (0, 0), (6, 6), (12, 12), (6, 0), (12, 0), (0, 6), (0, 12)}

def elt_sub(g):  # index of order-3 subgroup containing g
    return H3.index(norm(g))

kills = Counter(); surv = []
for a in good:
    fa = fvec(a)
    for b in good:
        fb = fvec(b)
        if any((fa[i], fb[i]) not in ALLOWED for i in range(13)):
            kills['P'] += 1; continue
        # phi on X: (3,3)->9, (0,k)->k ; phi* : (3,3)->9, (k,0)->k
        phi = [9 if fa[i] == 3 else (fb[i] if fa[i] == 0 else 0) for i in range(13)]
        phis = [9 if fa[i] == 3 else (fa[i] if fb[i] == 0 else 0) for i in range(13)]
        bad = False
        for vec in (phi, phis):
            if (324 + 2 * sum(vec)) % 27: bad = True
            for M in M9:
                s = sum(2 * vec[i] for i in range(13) if Hs[i] <= M)
                if (324 + s) % 9: bad = True
        if bad:
            kills['BX'] += 1; continue
        # local counts
        def local_ok(side_f, other_f, ch):
            # points of the side with stabilizers; type (c) on this side: side_f>0, other_f==0
            fixed = [k for k, i in enumerate(ch) if otypes[i][1] == 1]
            cunits = [i for i in range(13) if side_f[i] > 0 and other_f[i] == 0]
            for asg in itertools.product(fixed, repeat=len(cunits)):
                ok = True
                for k, i in enumerate(ch):
                    X = otypes[i][0]
                    s = 18
                    for j in range(13):
                        if Hs[j] <= X:
                            v = 0
                            if side_f[j] == 3: v = 3
                            if j in cunits and asg[cunits.index(j)] == k: v = side_f[j]
                            s += 2 * v
                    if s % len(X): ok = False; break
                if ok: return True
            return False
        if not local_ok(fa, fb, a) or not local_ok(fb, fa, b):
            kills['L'] += 1; continue
        surv.append((a, b))
print("kills:", dict(kills), " survivors:", len(surv))
pat = Counter()
for a, b in surv:
    fa, fb = fvec(a), fvec(b)
    pat[(tuple(sorted(Counter(zip(fa, fb)).items())), tuple(sorted(otypes[i][1] for i in a)), tuple(sorted(otypes[i][1] for i in b)))] += 1
for k, v in pat.items(): print(v, k)
