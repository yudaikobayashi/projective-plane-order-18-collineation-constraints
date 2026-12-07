r"""Conjecture Q as CNF (written independently of o5r/fsat2.py).
Q: 27 words in {0,1,2}^13, each column 9/9/9, pairwise agreement a<=5, pair tables N<=5,
   every word: c4 = #{partners with a=4} <= C4 and c5 = #{a=5} >= C5   (Q: C4=2, C5=14).
Symmetry breaking (all hold for the row-major lex-least matrix M in S = {orbit elements with row 0 = 0
[and, with CMIN, c4(row 0) minimal among all words]}; group = row perms x column perms x per-column S3):
  row0 = 0; rows 1..26 strictly increasing; columns strictly increasing (top-down);
  FNZ: first nonzero entry of every column is 1; row1 = 0^5 1^8 (needs C5>=1);
  CMIN (optional): c4(word 0) <= c4(E) for all E.
env: C4 (default 2), C5 (14), CAP (5; 0 = no pair cap), CMIN (1), ROW1 (1)
usage: python qsat.py out.cnf   (writes out.cnf and out.cnf.xmap)"""
import sys, os, itertools
from pysat.formula import IDPool
from pysat.card import CardEnc, EncType
NW, NL = 27, 13
C4 = int(os.environ.get('C4', '2')); C5 = int(os.environ.get('C5', '14'))
CAP = int(os.environ.get('CAP', '5')); CMIN = os.environ.get('CMIN', '1') == '1'
ROW1 = os.environ.get('ROW1', '1') == '1'
NOSB = os.environ.get('NOSB', '0') == '1'   # no symmetry breaking at all (for SYM searches)
SYM = os.environ.get('SYM')                  # 'c,t,k': impose an order-3 automorphism (see qsym notes)
if NOSB: ROW1 = False; CMIN = False

pool = IDPool(); cl = []
def new(*k): return pool.id(k)
def unary(lits, ub):
    """totalizer, both directions: out[j] <-> sum(lits) >= j+1, for j < ub+1 (sum clamped at ub+1)."""
    if len(lits) == 1: return [lits[0]]
    h = len(lits) // 2
    A = unary(lits[:h], ub); Bv = unary(lits[h:], ub)
    n = min(len(A) + len(Bv), ub + 1)
    R = [new('t', len(cl), k, pool.top) for k in range(n)]
    for i in range(len(A) + 1):
        for j in range(len(Bv) + 1):
            k = i + j
            if 1 <= k <= n:   # A>=i, B>=j -> R>=k
                cl.append([R[k-1]] + ([-A[i-1]] if i else []) + ([-Bv[j-1]] if j else []))
            if k < n:          # A<=i, B<=j -> R<=k
                cl.append([-R[k]] + ([A[i]] if i < len(A) else []) + ([Bv[j]] if j < len(Bv) else []))
    return R
def card(lits, lo=None, hi=None):
    if lo is not None and hi is not None and lo == hi:
        cl.extend(CardEnc.equals(lits=lits, bound=lo, vpool=pool, encoding=EncType.seqcounter).clauses); return
    if lo is not None: cl.extend(CardEnc.atleast(lits=lits, bound=lo, vpool=pool, encoding=EncType.seqcounter).clauses)
    if hi is not None: cl.extend(CardEnc.atmost(lits=lits, bound=hi, vpool=pool, encoding=EncType.seqcounter).clauses)

x = {(E, L, y): new('x', E, L, y) for E in range(NW) for L in range(NL) for y in range(3)}
for E in range(NW):
    for L in range(NL):
        cl.append([x[E, L, y] for y in range(3)])
        for y, y2 in itertools.combinations(range(3), 2): cl.append([-x[E, L, y], -x[E, L, y2]])
for L in range(NL):
    for y in range(3): card([x[E, L, y] for E in range(NW)], 9, 9)
# agreement and counts
GE = {}
for E, F in itertools.combinations(range(NW), 2):
    zs = []
    for L in range(NL):
        z = new('z', E, F, L); zs.append(z)
        for y in range(3):
            cl.append([z, -x[E, L, y], -x[F, L, y]]); cl.append([-z, -x[E, L, y], x[F, L, y]])
    R = unary(zs, 5)          # R[j] <-> a >= j+1, j=0..5
    cl.append([-R[5]])        # a <= 5
    GE[E, F] = GE[F, E] = R
is4 = {}
for E, F in itertools.combinations(range(NW), 2):
    R = GE[E, F]; v = new('is4', E, F)
    cl.append([-v, R[3]]); cl.append([-v, -R[4]]); cl.append([v, -R[3], R[4]])
    is4[E, F] = is4[F, E] = v
c4cnt = {}
for E in range(NW):
    others = [F for F in range(NW) if F != E]
    card([GE[E, F][4] for F in others], lo=C5)                # c5 >= C5
    if CMIN: c4cnt[E] = unary([is4[E, F] for F in others], C4 + 1)
    if C4 < 26:
        if CMIN: cl.append([-c4cnt[E][C4]])
        else: card([is4[E, F] for F in others], hi=C4)
if CMIN:
    for E in range(1, NW):
        for k in range(min(C4, 25) + 1):   # c4(E) <= k -> c4(0) <= k ; i.e. c4(0)>=k+1 -> c4(E)>=k+1
            cl.append([-c4cnt[0][k], c4cnt[E][k]])
if CAP:
    for L, L2 in itertools.combinations(range(NL), 2):
        for y in range(3):
            for y2 in range(3):
                ws = []
                for E in range(NW):
                    w = new('pc', E, L, y, L2, y2); ws.append(w)
                    cl.append([w, -x[E, L, y], -x[E, L2, y2]])
                card(ws, hi=CAP)
if SYM:
    c, t, k = map(int, SYM.split(','))
    gE = list(range(k)) + [k + 3 * (i // 3) + (i % 3 + 1) % 3 for i in range(NW - k)]
    pL = [3 * (L // 3) + (L % 3 + 1) % 3 if L < 3 * c else L for L in range(NL)]
    sh = [1 if 3 * c <= L < 3 * c + t else 0 for L in range(NL)]
    for E in range(NW):
        for L in range(NL):
            for y in range(3): cl.append([-x[E, L, y], x[gE[E], pL[L], (y + sh[L]) % 3]])
# symmetry breaking
for L in range(NL):
    if NOSB: break
    cl.append([x[0, L, 0]])
if ROW1:
    for L in range(NL): cl.append([x[1, L, 0 if L < 5 else 1]])
for L in range(NL if not NOSB else 0):
    for E in range(1, NW): cl.append([-x[E, L, 2]] + [x[E2, L, 1] for E2 in range(1, E)])
def lexlt(A, B, tag):
    """A <lex B strictly; A,B lists of cells (E,L)."""
    eq = None; alts = []
    for i, (a, b) in enumerate(zip(A, B)):
        lt = new('lt', tag, i); alts.append(lt)
        if eq: cl.append([-lt, eq])
        # lt -> a<b : forbid (a>=b)
        for va in range(3):
            for vb in range(va + 1):
                cl.append([-lt, -x[a + (va,)], -x[b + (vb,)]])
        e = new('eq', tag, i)
        for v in range(3): cl.append([-e, -x[a + (v,)], x[b + (v,)]])
        if eq: cl.append([-e, eq])
        eq = e
    cl.append(alts)
for E in range(1, NW - 1 if not NOSB else 1): lexlt([(E, L) for L in range(NL)], [(E + 1, L) for L in range(NL)], ('r', E))
for L in range(NL - 1 if not NOSB else 0): lexlt([(E, L) for E in range(NW)], [(E, L + 1) for E in range(NW)], ('c', L))

out = sys.argv[1]
with open(out, 'w', newline='\n') as fo:
    fo.write('p cnf %d %d\n' % (pool.top, len(cl)))
    fo.write(''.join(' '.join(map(str, c)) + ' 0\n' for c in cl))
with open(out + '.xmap', 'w') as fo:
    fo.write(' '.join(str(x[E, L, y]) for E in range(NW) for L in range(NL) for y in range(3)))
print('C4', C4, 'C5', C5, 'CAP', CAP, 'CMIN', CMIN, 'ROW1', ROW1, 'vars', pool.top, 'clauses', len(cl))
