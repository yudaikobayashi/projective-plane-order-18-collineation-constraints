"""For STD_3[n;g] files: per triple of block classes, the number of J's (3 blocks of the
three classes sharing 3 points); 'closed' = g^2 J's.  Also the dual (point classes)."""
import sys, itertools
from collections import Counter
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory/o3Eglue")
from jstat import load, blocks_of
g = int(sys.argv[1]); fn = sys.argv[2]
def stats(n, A):
    B = blocks_of(n, g, A)
    cls = [B[i*g:(i+1)*g] for i in range(n)]
    dist = Counter(); closed = 0
    for a, b, c in itertools.combinations(range(n), 3):
        cnt = 0
        for X in cls[a]:
            for Y in cls[b]:
                T = X & Y
                if any(T <= Z for Z in cls[c]): cnt += 1
        dist[cnt] += 1; closed += (cnt == g*g)
    return closed, dist
seen = Counter()
for n, A in load(g, fn):
    At = [[None]*n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            inv = [0]*g
            for x in range(g): inv[A[i][k][x]] = x
            At[k][i] = tuple(inv)
    s1 = stats(n, A); s2 = stats(n, At)
    seen[(s1[0], tuple(sorted(s1[1].items())), s2[0])] += 1
for k, v in seen.items(): print(v, "x  closed block triples", k[0], " J-per-triple dist", k[1], " closed point triples", k[2])
