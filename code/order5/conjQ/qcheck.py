r"""decode a cadical model with out.cnf.xmap and check Q directly; also print profiles.
usage: python qcheck.py model.out xmap  |  python qcheck.py --code file.txt"""
import sys, itertools
NW, NL = 27, 13
def decode(mf, xf):
    xs = list(map(int, open(xf).read().split()))
    tv = set()
    for line in open(mf):
        if line.startswith('v'): tv.update(int(t) for t in line.split()[1:] if int(t) > 0)
    M = [[None]*NL for _ in range(NW)]; i = 0
    for E in range(NW):
        for L in range(NL):
            vals = [y for y in range(3) if xs[i+y] in tv]; i += 3
            assert len(vals) == 1; M[E][L] = vals[0]
    return M
def check(M):
    bal = all(sorted(sum(1 for E in range(NW) if M[E][L] == y) for y in range(3)) == [9,9,9] for L in range(NL))
    a = lambda E, F: sum(M[E][L] == M[F][L] for L in range(NL))
    amax = max(a(E, F) for E, F in itertools.combinations(range(NW), 2))
    N = max(sum(1 for E in range(NW) if M[E][L] == y and M[E][L2] == y2)
            for L, L2 in itertools.combinations(range(NL), 2) for y in range(3) for y2 in range(3))
    prof = [tuple(sum(1 for F in range(NW) if F != E and a(E, F) == k) for k in range(6)) for E in range(NW)]
    print('balance', bal, ' max a', amax, ' max N', N, ' max c4', max(p[4] for p in prof), ' min c5', min(p[5] for p in prof))
    from collections import Counter
    print('profiles (c0..c5):', dict(Counter(prof)))
    return prof
if __name__ == '__main__':
    if sys.argv[1] == '--code':
        M = [[int(c) for c in l.strip()] for l in open(sys.argv[2]) if l.strip()]
    else: M = decode(sys.argv[1], sys.argv[2])
    for r in M: print(''.join(map(str, r)))
    check(M)
