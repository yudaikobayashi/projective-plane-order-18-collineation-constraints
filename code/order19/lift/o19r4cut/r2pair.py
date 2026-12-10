"""Exact R2 test for rows 12,13 of r4#0 including the 1-cell labels (NOTES §3).
For each kept level-2 cube count N = #(y4, x5, phi): y4 = row-13 label in col 4, x5 = row-12 label in col 5,
phi = pairing of the remaining 10+10 one-cell labels (shared columns) with all 18 cross differences distinct."""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ('../o19fullSAT', '../o19Ksat', '../gap', '..'):
    sys.path.insert(0, os.path.join(HERE, d))
from gen2 import read_Ks
from cube import skeletons
p = 19
K = read_Ks(os.path.join(HERE, '..', 'o19rK', 'K_r4_all.txt'))[0]
LA = skeletons(K[12], p, True); LB = skeletons(K[13], p, False)
keep = [tuple(map(int, l.split(':'))) for l in open(os.path.join(HERE, '..', 'gap', 'keep_0.txt')).read().split()]
Z = set(range(1, p))

def count(skA, skB):
    dA = dict(skA); dB = dict(skB)
    A4, A3, B4, B3 = set(dA[4]), set(dA[8]), set(dB[5]), set(dB[9])
    R12 = Z - A4 - A3; R13 = Z - B4 - B3
    tot = 0
    for y4 in R13 - A4:
        D1 = {(y4 - a) % p for a in A4}
        for x5 in R12 - B4:
            D2 = {(b - x5) % p for b in B4}
            if D1 & D2: continue
            need = Z - D1 - D2
            xs = sorted(R12 - {x5}); ys = R13 - {y4}
            def rec(t, used_y, left):
                if t == len(xs): return 1
                x = xs[t]; c = 0
                for y in ys:
                    if y in used_y: continue
                    d = (y - x) % p
                    if d in left:
                        c += rec(t + 1, used_y | {y}, left - {d})
                return c
            tot += rec(0, frozenset(), frozenset(need))
    return tot

if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    out = open(os.path.join(HERE, f'r2pair_{lo}_{hi}.txt'), 'w')
    for (i, k) in keep[lo:hi]:
        out.write(f'{i}:{k} {count(LA[i], LB[k])}\n'); out.flush()
