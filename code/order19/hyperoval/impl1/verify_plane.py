# Independent check: build the full plane of order n=p-1 from (starter, M_1.., passant classes) printed by
# "zext verify p file" and check the projective-plane axioms (every two points on exactly one line, n+1 points per line).
# usage: verify_plane.py p zext_verify_output
import sys, itertools
p = int(sys.argv[1]); n = p - 1
blocks = []; cur = None
for line in open(sys.argv[2]):
    w = line.split()
    if not w: continue
    if w[0] == 'STARTER':
        cur = {'M': [], 'C': []}; blocks.append(cur)
        cur['M'].append([tuple(map(int, t.split('-'))) for t in w[1:]])
    elif cur is not None and w[0].startswith('M') and w[0][1:].isdigit():
        cur['M'].append([tuple(map(int, t.split('-'))) for t in w[1:]])
    elif cur is not None and w[0] == 'CLASS':
        pts = []
        for t in w[2:]:
            a, b = t.strip('()').split(','); pts.append((int(a), int(b)))
        cur['C'].append(pts)
for bi, B in enumerate(blocks):
    Ms = B['M']; R = len(Ms)  # R = n-1 point orbits off H
    INF = 'P'
    pts = [INF] + [('o', x) for x in range(p)] + [(i, t) for i in range(R) for t in range(p)]
    idx = {q: k for k, q in enumerate(pts)}
    def F(i, t):
        return {frozenset((INF, t))} | {frozenset(((a + t) % p, (b + t) % p)) for a, b in Ms[i]}
    Fm = {(i, t): F(i, t) for i in range(R) for t in range(p)}
    lines = []
    # P-lines
    for x in range(p):
        lines.append({INF, ('o', x)} | {(i, x) for i in range(R)})
    # secants inside O
    for a, b in itertools.combinations(range(p), 2):
        e = frozenset((a, b))
        lines.append({('o', a), ('o', b)} | {q for q in Fm if e in Fm[q]})
    # l
    lines.append({(0, t) for t in range(p)})
    # passants: translates of Q + class
    for C in B['C']:
        base = [(0, 0)] + C
        for r in range(p):
            lines.append({(i, (t + r) % p) for i, t in base})
    N = len(pts)
    ok = len(lines) == N == n * n + n + 1 and all(len(L) == n + 1 for L in lines)
    cnt = {}
    for L in lines:
        for a, b in itertools.combinations(sorted(idx[q] for q in L), 2):
            cnt[(a, b)] = cnt.get((a, b), 0) + 1
    ok = ok and len(cnt) == N * (N - 1) // 2 and all(v == 1 for v in cnt.values())
    print(f"block {bi}: points {N} lines {len(lines)} sizes {set(len(L) for L in lines)} pairs {len(cnt)}/{N*(N-1)//2} -> {'PLANE OK' if ok else 'FAIL'}")
