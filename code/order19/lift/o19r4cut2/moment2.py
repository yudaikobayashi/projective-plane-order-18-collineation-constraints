"""first-moment identity check on cfpy witnesses (r4#0, rows 12,13 and third row 14 with its 4 in SH column 10):
delta_u = y_g - x_g == (w5 - x5) - (w4 - y4) mod 19 for the pair u in column 10.  usage: python -I moment2.py iA:iB,... SEED"""
import sys, os, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cfpy
K, _ = cfpy.getK('0'); A, B, r = 12, 13, 14; p = 19
C = cfpy.Ctx(K, A, B); LA = cfpy.skeletons(K[A], True); LB = cfpy.skeletons(K[B], False)
rnd = random.Random(int(sys.argv[2])); ok = bad = 0
for c in sys.argv[1].split(','):
    iA, iB = map(int, c.split(':'))
    for pr in C.pairings(LA[iA], LB[iB]):
        if not C.exists(LA[iA], LB[iB], pr, r): continue
        w = C.witness; x5 = dict(pr[0])[5]; y4 = dict(pr[1])[4]
        cell = {c[1]: c for c in w if c[0] == 'cell'}
        (xg, yg) = cell[10][2]; w4 = list(cell[4][3])[0]; w5 = list(cell[5][3])[0]
        l, rr = (yg - xg) % p, ((w5 - x5) - (w4 - y4)) % p
        ok += l == rr; bad += l != rr
print('witnesses', ok + bad, 'identity holds', ok, 'fails', bad)
