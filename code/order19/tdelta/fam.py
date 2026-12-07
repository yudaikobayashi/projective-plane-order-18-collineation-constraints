# pi_x (x in Z19^*) in PGL(2,16), pi_1 = id, every T_d = {pi_{x+d} pi_x^-1 : x, x+d != 0} sharply transitive on PG(1,16).
# distinct=True: also id not in any T_d (all pi_x distinct), i.e. no T_d is the subgroup C (lemma A).
# Candidates come from the coset structure (sharp.py: sharply transitive sets = Singer cosets); every
# placed element is additionally checked pairwise (fully different), so correctness of a found solution is direct.
import sys, time
from grp import *
pgl, G = build()
D17 = [g for g in pgl if is_der(g)]
assert len(D17) == 1920
ALLP = sorted(pgl)
distinct = sys.argv[1] == "1" if len(sys.argv) > 1 else True
# PGammaL conjugacy class reps among PGL elements (pi_2 = pi_2 pi_1^-1 in T_1, any element)
seen = set(); reps = []
for g in ALLP:
    if (distinct and g == ID) or g in seen: continue
    reps.append(g)
    for h in G: seen.add(compose(compose(h, g), inverse(h)))
ALL = [g for g in ALLP if not (distinct and g == ID)]
print("PGammaL classes of PGL elements used for pi_2:", len(reps))

def fully_diff(a, b): return all(a[i] != b[i] for i in range(17))

def coset(T):
    a, b = T[0], T[1]
    c = compose(b, inverse(a)); H = [ID]; x = c
    while x != ID: H.append(x); x = compose(c, x)
    return [compose(h, a) for h in H]

pi = {1: ID}
T = {d: [] for d in range(1, 19)}
nodes = 0; sols = []
def rec(y):
    global nodes
    nodes += 1
    if y == 19:
        sols.append(dict(pi)); return
    cand = None
    for x in pi:
        d = (y - x) % 19
        if len(T[d]) >= 2:
            co = coset(T[d])
            if distinct and ID in co: return  # T_d would be the subgroup C (contains id): excluded
            cs = {compose(h, pi[x]) for h in co}
            cand = cs if cand is None else cand & cs
    cand = ALL if cand is None else [g for g in cand if not (distinct and g == ID)]
    for p in cand:
        if distinct and any(p == q for q in pi.values()): continue
        added = []; ok = True
        for x in list(pi):
            q = pi[x]
            for d, t in (((y - x) % 19, compose(p, inverse(q))), ((x - y) % 19, compose(q, inverse(p)))):
                if all(fully_diff(t, s) for s in T[d]):
                    T[d].append(t); added.append(d)
                else:
                    ok = False; break
            if not ok: break
        if ok:
            pi[y] = p; rec(y + 1); del pi[y]
        for d in added: T[d].pop()

t0 = time.time()
for r in reps:
    pi[2] = r
    T[1].append(r); T[18].append(inverse(r))
    rec(3)
    T[1].pop(); T[18].pop(); del pi[2]
    print("rep done, nodes", nodes, "solutions so far", len(sols), "%.1fs" % (time.time() - t0), flush=True)
print("distinct =", distinct, " solutions:", len(sols))
for s in sols[:3]:
    print("sample: number of distinct pi:", len(set(s.values())))
