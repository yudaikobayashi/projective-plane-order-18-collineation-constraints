"""Swap lemma for level-2 cubes [proved, NOTES §3.2]: if tau in Aut(K) (t = 0) swaps rows A,B, keep only cubes
(i,k) with cls(tau(skB_k)) >= i, where cls = index of the multiplier class among the canonical row-A skeletons.
usage: python -I swap.py KFILE IDX A B P  -> prints kept count, writes keep_<idx>.txt (i:k per line)"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'o19fullSAT')); sys.path.insert(0, os.path.join(HERE, '..', 'o19Ksat'))
from gen2 import read_Ks, autK
from cube import skeletons
fn, idx, A, B, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
K = read_Ks(fn)[idx]
tau = next(g for g in autK(K, with_transpose=False) if g[1][A] == B and g[1][B] == A)
al, be = tau[1], tau[2]
LA = skeletons(K[A], p, True); LB = skeletons(K[B], p, False)
def key(sk, u):
    return tuple(sorted((j, tuple(sorted(u * x % p for x in xs))) for j, xs in sk))
canon = {key(sk, 1): i for i, sk in enumerate(LA)}
def cls(sk):  # sk: skeleton of row A (columns of row A)
    return canon[min(key(sk, u) for u in range(1, p))]
keep = []
for k, sk in enumerate(LB):
    img = [(be[j], xs) for j, xs in sk]  # tau maps cell (B,j) to (A, beta j), same x-set
    c = cls(img)
    keep += [(i, k) for i in range(len(LA)) if c >= i]
open(os.path.join(HERE, f'keep_{idx}.txt'), 'w').write('\n'.join(f'{i}:{k}' for i, k in keep))
print('total', len(LA) * len(LB), 'kept', len(keep))
