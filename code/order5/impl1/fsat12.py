r"""Calibration CNF: the n=12 Fano analogue of the F-code question (16 words in F2^7, columns 8/8,
a + delta = 5 with delta-profile a merge of {4,4,2^8,1,1} over 15 partners, pair tables N in {3,4,5}).
Symmetry breaking: word 0 = 0, rows strictly lex, columns strictly lex (columns distinct: N <= 5 < 8).
mode: real | ctrl (ctrl: replace the profile by 'no profile, only a<=5 and N in {3,4,5}' -> should be SAT?)
usage: python fsat12.py mode out.cnf"""
import sys, itertools
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
from fsat2 import tot2
from linF import merges
NW, NL = 16, 7
mode = sys.argv[1]
import os
LOWCAP = os.environ.get("LOWCAP", "1") == "1"
NOCAP = os.environ.get("NOCAP") == "1"
pool = IDPool(); cl = []
x = {(E, L): pool.id(('x', E, L)) for E in range(NW) for L in range(NL)}
for L in range(NL):
    cl.extend(CardEnc.equals([x[E, L] for E in range(NW)], 8, vpool=pool, encoding=EncType.seqcounter).clauses)
    cl.append([-x[0, L]])
ind = {}; GE = {}
NEWC = os.environ.get('NEWC', '1') == '1'  # n=12 analogue of (H1)+(H3), constant c = NL+5 = 12
for E, E2 in itertools.combinations(range(NW), 2):
    zs = []
    for L in range(NL):
        z = pool.id(('z', E, E2, L)); zs.append(z); a, b = x[E, L], x[E2, L]
        cl += [[-z, -a, b], [-z, a, -b], [z, a, b], [z, -a, -b]]
    r = tot2(zs, 7, pool, cl); ge = lambda j: r[j - 1]; GE[E, E2] = r
    cl.append([-ge(6)])
    bits = []
    for k in range(6):
        bb = pool.id(('ind', E, E2, k)); bits.append(bb)
        lo = ge(k) if k else None; hi = ge(k + 1)
        if lo: cl.append([-bb, lo])
        cl.append([-bb, -hi]); cl.append([bb] + ([-lo] if lo else []) + [hi])
    ind[E, E2] = ind[E2, E] = bits
if mode == 'real':
    OK = set()
    for g in merges([4, 4, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1]):
        if len(g) > 15: continue
        c = [0] * 6
        for v in g: c[5 - v] += 1
        c[5] = 15 - len(g); OK.add(tuple(c))
    if NEWC: OK = set(t for t in OK if sum(t[k] * k * (k - 1) // 2 for k in range(6)) <= 70)
    for E in range(NW):
        cnt = [tot2([ind[E, E2][k] for E2 in range(NW) if E2 != E], 15, pool, cl) for k in range(6)]
        ys = []
        for t in sorted(OK):
            y = pool.id(('y', E, t)); ys.append(y)
            for k in range(6):
                if t[k] >= 1: cl.append([-y, cnt[k][t[k] - 1]])
                if t[k] < len(cnt[k]): cl.append([-y, -cnt[k][t[k]]])
        cl.append(ys)
for L, L2 in itertools.combinations(range(NL), 2):
    for y in range(2):
        for y2 in range(2):
            ws = []
            for E in range(NW):
                w = pool.id(('w', E, L, y, L2, y2)); ws.append(w)
                u = x[E, L] if y else -x[E, L]; v = x[E, L2] if y2 else -x[E, L2]
                cl += [[w, -u, -v], [-w, u], [-w, v]]
            if LOWCAP: cl.extend(CardEnc.atleast(ws, 3, vpool=pool, encoding=EncType.seqcounter).clauses)
            if not NOCAP: cl.extend(CardEnc.atmost(ws, 5, vpool=pool, encoding=EncType.seqcounter).clauses)
if NEWC:  # n=12: no 3 words pairwise a<=1, no 4 pairwise a<=2, no 5 pairwise a=5
    for S in itertools.combinations(range(NW), 3): cl.append([GE[p][1] for p in itertools.combinations(S, 2)])
    for S in itertools.combinations(range(NW), 4): cl.append([GE[p][2] for p in itertools.combinations(S, 2)])
    for S in itertools.combinations(range(NW), 5): cl.append([-GE[p][4] for p in itertools.combinations(S, 2)])
def lex(A, B, tag):
    eqp = None; alts = []
    for i, (a, b) in enumerate(zip(A, B)):
        lt = pool.id(('lt', tag, i)); alts.append(lt)
        if eqp: cl.append([-lt, eqp])
        cl.extend([[-lt, -a], [-lt, b]])
        e = pool.id(("eq", tag, i)); cl.extend([[-e, -a, b], [-e, a, -b]])
        if eqp: cl.append([-e, eqp])
        eqp = e
    cl.append(alts)
for E in range(NW - 1): lex([x[E, L] for L in range(NL)], [x[E + 1, L] for L in range(NL)], ('r', E))
for L in range(NL - 1): lex([x[E, L] for E in range(NW)], [x[E, L + 1] for E in range(NW)], ('c', L))
with open(sys.argv[2], 'w') as fo:
    fo.write('p cnf %d %d\n' % (pool.top, len(cl)))
    for c in cl: fo.write(' '.join(map(str, c)) + ' 0\n')
print(mode, 'vars', pool.top, 'clauses', len(cl))
