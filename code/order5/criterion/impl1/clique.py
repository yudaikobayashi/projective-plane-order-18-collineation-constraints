# Step 2: columns = partitions of the 27 words into 3 candidate sets; two columns compatible iff
# all 9 cross pairs have v^T A^{-1} w = 1/39 (exact) and |v & w| <= 5 (F4).
# F exists  <=>  13 pairwise compatible columns (then Y^T A^{-1} Y = I - Pi_K  =>  Y Y^T = A).
try:  # BelowNormal priority (Windows only)
    import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)
except Exception:
    pass
import sys, numpy as np
from fractions import Fraction as Fr
from cand import Amat, exact_inv
FULL = (1 << 27) - 1
def bits(m): return [i for i in range(27) if m >> i & 1]

def run(tag, F4=True):
    if tag.startswith('cls'):
        B = np.load(f'../data/B_cls{tag[3]}.npy'); B = B.T if tag[4] == 'd' else B; A = Amat(B)
    else:
        F = np.load(tag + '.npy'); A = (F[:, None, :] == F[None, :, :]).sum(2)
    masks = [int(m) for m in np.load(f'cand_{tag}.npy')]
    Ae = exact_inv(A)
    def ip(m1, m2): return sum(Ae[i][j] for i in bits(m1) for j in bits(m2))
    S = set(masks)
    parts = set()
    for a in masks:
        for b in masks:
            if a & b == 0 and (FULL ^ a ^ b) in S:
                parts.add(tuple(sorted((a, b, FULL ^ a ^ b))))
    parts = sorted(parts)
    used = set(x for p in parts for x in p)
    # exact cross values between candidate sets that occur in partitions
    U = sorted(used); val = {}
    for i, x in enumerate(U):
        for y in U[i+1:]:
            if x & y == 0: continue  # disjoint sets cannot be in different compatible columns? (they can; compute anyway)
    def comp(p, q):
        for x in p:
            for y in q:
                if F4 and bin(x & y).count('1') > 5: return False
                key = (min(x, y), max(x, y))
                if key not in val: val[key] = ip(x, y)
                if val[key] != Fr(1, 39): return False
        return True
    n = len(parts)
    adj = [set(j for j in range(n) if j != i and comp(parts[i], parts[j])) for i in range(n)]
    deg = [len(a) for a in adj]
    # max clique (simple branch and bound; graphs are tiny)
    best = []
    def expand(R, P):
        nonlocal best
        if len(R) > len(best): best = R[:]
        if len(R) + len(P) <= len(best): return
        for v in sorted(P):
            if len(R) + len(P) <= len(best): return
            expand(R + [v], P & adj[v]); P = P - {v}
    expand([], set(range(n)))
    print(tag, 'F4' if F4 else 'noF4', 'cand', len(masks), 'partitions', n, 'sets used', len(used), 'maxdeg', max(deg, default=0),
          'max clique', len(best), flush=True)
    if len(best) >= 13:
        cols = [parts[i] for i in best[:13]]
        F = np.zeros((27, 13), int)
        for L, p in enumerate(cols):
            for s, m in enumerate(p):
                for i in bits(m): F[i, L] = s
        A2 = (F[:, None, :] == F[None, :, :]).sum(2)
        print('   recovered F: A2 == A', bool((A2 == A).all()))
    return n, best

if __name__ == '__main__':
    for t in sys.argv[1:]: run(t.lstrip('-'), F4=not t.startswith('-'))
