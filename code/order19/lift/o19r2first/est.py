"""Heuristic size of the column-free pair enumeration ("generalized groups", GG) vs the cube count of o19scout.

For rows A, B: groups = columns with the same (K_A, K_B) (not both 0).  A pair solution up to multipliers and
permutations of the columns inside a group has expected count
    N(A,B) ~ Lab(A) Lab(B) P2 / (18 prod_t n_t!)
Lab(tau) = number of R1-valid labelled rows of type tau (labelled skeletons x (#singletons)!), P2 = probability of R2,
calibrated on Q's [4,3]x[4,3] pair (1,826,165 pairings, cf.c).  [heuristic]
usage: python -I est.py KFILE OUT [--top TYPESFILE]
"""
import sys, math, collections, json
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
F = math.factorial
SKL = {(4, 3): 1008, (3, 3, 3): 88320, (4, 2, 2, 2): 1656288, (3, 3, 2, 2, 2): 29029392, (2,) * 9: 155514240, (3, 2, 2, 2, 2, 2, 2): 189452 * 18 * 720}
CAN = {(4, 3): 56, (3, 3, 3): 4912, (4, 2, 2, 2): 92016, (3, 3, 2, 2, 2): 1612744}
def mult(t):
    m = F(18)
    for k in t: m //= F(k)
    return m
def lab(t):
    ns = 18 - sum(t)
    if t in SKL: return SKL[t] * F(ns)
    return mult(t) * 3e-4          # [3,2^6]: not counted, heuristic R1 ratio
def rtype(r): return tuple(sorted((k for k in r if k >= 2), reverse=True))
# calibration: Q pair (A,B) = [4,3] rows, 10 SH columns, other groups singletons
QA = [3,1,0,0,0,1,1,1,1,1,1,4,0,1,1,1,1]; QB = [0,4,0,0,0,1,1,1,1,1,1,1,3,1,1,1,1]
def gfac(ra, rb):
    c = collections.Counter((x, y) for x, y in zip(ra, rb) if x or y)
    return math.prod(F(n) for n in c.values())
P2 = 1826165 * 18 * gfac(QA, QB) / (lab((4, 3)) ** 2)
def est(ra, rb): return lab(rtype(ra)) * lab(rtype(rb)) * P2 / (18 * gfac(ra, rb))
def cubes(ra, rb):
    ta, tb = rtype(ra), rtype(rb)
    if ta not in CAN or tb not in CAN: return float('inf')
    return min(CAN[ta] * SKL[tb], CAN[tb] * SKL[ta])
def parse(s):
    return [list(map(int, r)) for r in s.strip().split(',')]
if __name__ == '__main__':
    print('P2 calibrated', P2, file=sys.stderr)
    out = open(sys.argv[2], 'w')
    hist_c = collections.Counter(); hist_g = collections.Counter(); joint = collections.Counter()
    for ci, line in enumerate(open(sys.argv[1])):
        if not line.strip(): continue
        K = parse(line.split()[0]); KT = [list(c) for c in zip(*K)]
        bc = (float('inf'),); bg = (float('inf'),)
        for side, M in (('K', K), ('T', KT)):
            for a in range(17):
                for b in range(a + 1, 17):
                    c = cubes(M[a], M[b]); g = est(M[a], M[b])
                    if c < bc[0]: bc = (c, side, a, b)
                    if g < bg[0]: bg = (g, side, a, b, gfac(M[a], M[b]), rtype(M[a]), rtype(M[b]))
        out.write(json.dumps(dict(c=ci, cube=bc, gg=[bg[0], bg[1], bg[2], bg[3], bg[4], bg[5], bg[6]])) + '\n')
        lc = math.floor(math.log10(bc[0])) if bc[0] < float('inf') else 99; lg = math.floor(math.log10(max(bg[0], 1)))
        hist_c[lc] += 1; hist_g[lg] += 1; joint[(lc >= 11, lg)] += 1
    print('cube log10 hist', sorted(hist_c.items()))
    print('GG   log10 hist', sorted(hist_g.items()))
    print('classes with cheapest cube >= 1e11: GG log10 hist', sorted((k[1], v) for k, v in joint.items() if k[0]))
