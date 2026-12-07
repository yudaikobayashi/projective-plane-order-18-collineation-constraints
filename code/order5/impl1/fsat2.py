r"""Angle 3: CNF for the outer-word code F (27 words, F3^13, columns 9/9/9, agreements a <= 5,
per-word agreement profile in the B-admissible list), with sound symmetry breaking:
  word 0 = 0^13 (value symmetry), rows strictly lex increasing (row symmetry; rows are distinct since a<=5),
  columns strictly lex increasing (column symmetry S13; columns are distinct since N_{LL'} <= 5).
  (Doubly-lex: every row/column-permutation orbit contains a doubly lex-sorted matrix; the zero row stays first.)
modes:  prof   = full B-admissible profile (the real question)
        simp   = a <= 5 and >= 14 partners with a = 5
        ctrl4  = positive control: all a == 4 (the [13,3,9] simplex code is a solution)
usage: python fsat2.py (two-directional counters) mode out.cnf"""
import sys, itertools
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType, ITotalizer
from linF import merges
NW, NL = 27, 13
import os
PAIRCAP = os.environ.get('PAIRCAP', '1') == '1'
NEWC = os.environ.get('NEWC', '1') == '1'  # (H1)+(H3) of NOTES section 6

def tot2(lits, ub, pool, cl):
    """unary counter with both directions: out[j] <-> (sum >= j+1), j < ub (outputs above ub are clamped)."""
    def rec(ls):
        if len(ls) == 1: return [ls[0]]
        h = len(ls) // 2; a = rec(ls[:h]); b = rec(ls[h:])
        n = min(len(a) + len(b), ub + 1)
        r = [pool.id(('tot', id(cl), len(cl), k, pool.top)) for k in range(n)]
        for i in range(len(a) + 1):
            for j in range(len(b) + 1):
                k = i + j
                # up: a>=i & b>=j -> r>=k
                if 1 <= k <= n:
                    c = [r[k - 1]]
                    if i: c.append(-a[i - 1])
                    if j: c.append(-b[j - 1])
                    cl.append(c)
                # down: a<i+1 & b<j+1 -> r<k+1   (i.e. not r[k])
                if k < n:
                    c = [-r[k]]
                    if i < len(a): c.append(a[i])
                    if j < len(b): c.append(b[j])
                    cl.append(c)
        return r
    return rec(list(lits))
def build(mode, fix0=None):
    pool = IDPool(); cl = []
    x = {(E, L, y): pool.id(('x', E, L, y)) for E in range(NW) for L in range(NL) for y in range(3)}
    def card_eq(lits, k):
        cl.extend(CardEnc.equals(lits=lits, bound=k, vpool=pool, encoding=EncType.seqcounter).clauses)
    for E in range(NW):
        for L in range(NL): card_eq([x[E, L, y] for y in range(3)], 1)
    for L in range(NL):
        for y in range(3): card_eq([x[E, L, y] for E in range(NW)], 9)
    for L in range(NL): cl.append([x[0, L, 0]])
    # agreement bits
    z = {}
    for E, E2 in itertools.combinations(range(NW), 2):
        for L in range(NL):
            v = pool.id(('z', E, E2, L)); z[E, E2, L] = v
            for y in range(3):
                cl.append([v, -x[E, L, y], -x[E2, L, y]])
                cl.append([-v, -x[E, L, y], x[E2, L, y]])
    # unary count of agreements per pair: u[E,E2][j] <-> a >= j+1  (totalizer)
    ind = {}; GE = {}
    for E, E2 in itertools.combinations(range(NW), 2):
        lits = [z[E, E2, L] for L in range(NL)]
        rr = tot2(lits, 7, pool, cl); GE[E, E2] = rr
        ge = lambda j: (rr[j - 1] if j >= 1 else None)  # a >= j
        if mode == 'ctrl4':
            cl.append([ge(4)]); cl.append([-ge(5)]); continue
        cl.append([-ge(6)])  # a <= 5
        bits = []
        for k in range(6):
            b = pool.id(('ind', E, E2, k)); bits.append(b)
            lo = ge(k) if k >= 1 else None; hi = ge(k + 1)
            # b <-> (a>=k) & !(a>=k+1)
            if lo: cl.append([-b, lo])
            cl.append([-b, -hi])
            cl.append([b] + ([-lo] if lo else []) + [hi])
        ind[E, E2] = ind[E2, E] = bits
    if NEWC and mode != 'ctrl4':
        # (H3) from 0 <= PAP <= 18: no 4 words pairwise a<=1, no 5 words pairwise a<=2  (K8 for a=5 omitted: 2.2M clauses)
        for S in itertools.combinations(range(NW), 4):
            cl.append([GE[p][1] for p in itertools.combinations(S, 2)])   # some pair has a>=2
        for S in itertools.combinations(range(NW), 5):
            cl.append([GE[p][2] for p in itertools.combinations(S, 2)])   # some pair has a>=3
    if mode == 'simp':
        for E in range(NW):
            lits = [ind[E, E2][5] for E2 in range(NW) if E2 != E]
            cl.extend(CardEnc.atleast(lits=lits, bound=14, vpool=pool, encoding=EncType.seqcounter).clauses)
    if mode in ('prof', 'profctrl', 'profsimp') and PAIRCAP and (mode != 'profsimp' or os.environ.get('SIMPCAP') == '1'):
        # N_{LL'}(y,y') <= 5  (from (a): H + N = 5 with H >= 0); sigma-free consequence
        for L, L2 in itertools.combinations(range(NL), 2):
            for y in range(3):
                for y2 in range(3):
                    lits = []
                    for E in range(NW):
                        w = pool.id(('pc', E, L, y, L2, y2)); lits.append(w)
                        cl.append([w, -x[E, L, y], -x[E, L2, y2]])  # (x & x') -> w  (enough for an upper bound)
                    cl.extend(CardEnc.atmost(lits=lits, bound=5, vpool=pool, encoding=EncType.seqcounter).clauses)
    if mode in ('prof', 'profctrl', 'profsimp'):
        OK = set()
        for g in merges([4, 4, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1]):
            c = [0] * 6
            for v in g: c[5 - v] += 1
            c[5] = 26 - len(g); OK.add(tuple(c))
        if NEWC:  # (H1): c2(E) = sum C(a,2) <= 195
            OK = set(t for t in OK if sum(t[k] * k * (k - 1) // 2 for k in range(6)) <= 195)
        if mode == 'profctrl': OK.add((0, 0, 0, 0, 26, 0))
        if mode == 'profsimp': OK = {(0, 0, 0, 0, 26, 0)}
        OK = sorted(OK)
        for E in range(NW):
            cnt = []
            for k in range(6):
                lits = [ind[E, E2][k] for E2 in range(NW) if E2 != E]
                cnt.append(tot2(lits, 26 if mode in ('profctrl', 'profsimp') else 21, pool, cl))
            ys = []
            for tup in OK:
                yv = pool.id(('prof', E, tup)); ys.append(yv)
                for k in range(6):
                    c = tup[k]
                    if c >= 1: cl.append([-yv, cnt[k][c - 1]])     # count >= c
                    if c < len(cnt[k]): cl.append([-yv, -cnt[k][c]])  # not count >= c+1
            cl.append(ys)
            if fix0 is not None and E == 0: cl.append([pool.id(('prof', 0, tuple(fix0)))])
    # strict lex on rows (as sequences of values; one-hot order 0<1<2): encode via value bits
    def val_ge(E, L, y):  # value >= y as clause literal list: OR_{y'>=y} x
        return [x[E, L, yy] for yy in range(y, 3)]
    def lex_less(seqA, seqB, tag):
        # seqA, seqB: lists of (E,L) positions; encode A <lex B strictly using prefix-equality aux
        eqprev = None; alts = []
        for i, ((Ea, La), (Eb, Lb)) in enumerate(zip(seqA, seqB)):
            # lt_i: A_i < B_i and all previous equal
            lt = pool.id(('lt', tag, i)); alts.append(lt)
            if eqprev: cl.append([-lt, eqprev])
            # A_i < B_i : for each pair va<vb
            opts = []
            for va in range(3):
                for vb in range(va + 1, 3):
                    o = pool.id(('lto', tag, i, va, vb)); opts.append(o)
                    cl.append([-o, x[Ea, La, va]]); cl.append([-o, x[Eb, Lb, vb]])
            cl.append([-lt] + opts)
            # eq_i: prefix equal through i
            e = pool.id(('eq', tag, i))
            for v in range(3): cl.append([-e, -x[Ea, La, v], x[Eb, Lb, v]])
            if eqprev: cl.append([-e, eqprev])
            eqprev = e
        cl.append(alts)
    for E in range(NW - 1):
        lex_less([(E, L) for L in range(NL)], [(E + 1, L) for L in range(NL)], ('r', E))
    for L in range(NL - 1):
        lex_less([(E, L) for E in range(NW)], [(E, L + 1) for E in range(NW)], ('c', L))
    return cl, pool
if __name__ == '__main__':
    mode, out = sys.argv[1], sys.argv[2]
    fix0 = tuple(int(t) for t in sys.argv[3].split(',')) if len(sys.argv) > 3 else None
    cl, pool = build(mode, fix0)
    with open(out, 'w') as fo:
        fo.write('p cnf %d %d\n' % (pool.top, len(cl)))
        for c in cl: fo.write(' '.join(map(str, c)) + ' 0\n')
    print(mode, 'vars', pool.top, 'clauses', len(cl))
