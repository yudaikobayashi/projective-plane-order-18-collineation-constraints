# All sharply transitive subsets S of PGammaL(2,16) (|S|=17) containing id.
# S\{id} = 16 derangements, pairwise "fully different" (s^-1 t derangement); branch on image of point 0.
import time
from grp import *
pgl, G = build()
D = [g for g in G if is_der(g)]
N = len(D)
idx = {g: i for i, g in enumerate(D)}
inv = [inverse(g) for g in D]
print("derangements in PGammaL:", N, " in PGL:", sum(g in pgl for g in D))
compat = [0] * N
for i in range(N):
    m = 0
    for j in range(N):
        if i != j and is_der(compose(inv[i], D[j])): m |= 1 << j
    compat[i] = m
byimg = [0] * 17
for i, g in enumerate(D): byimg[g[0]] |= 1 << i
sols = []
def rec(v, mask, chosen):
    if v == 17:
        sols.append(list(chosen)); return
    c = mask & byimg[v]
    while c:
        b = c & -c; c ^= b; i = b.bit_length() - 1
        chosen.append(i); rec(v + 1, mask & compat[i], chosen); chosen.pop()
t = time.time()
rec(1, (1 << N) - 1, [])
print("solutions:", len(sols), "time %.1fs" % (time.time() - t))
outside = 0; groups = 0
for s in sols:
    S = [ID] + [D[i] for i in s]
    if any(g not in pgl for g in S): outside += 1
    Ss = set(S)
    if all(compose(a, b) in Ss for a in S for b in S): groups += 1
print("with element outside PGL:", outside, " closed under product (subgroups):", groups)
# Singer subgroups count
sing = {frozenset(ID if k == 0 else None for k in []) }
cyc = set()
for g in D:
    if g in pgl:
        H = [ID]; x = g
        while x != ID: H.append(x); x = compose(g, x)
        cyc.add(frozenset(H))
print("distinct cyclic subgroups gen by PGL derangements:", len(cyc), {len(h) for h in cyc})
print("solution sets == these subgroups:", {frozenset([ID] + [D[i] for i in s]) for s in sols} == cyc)
