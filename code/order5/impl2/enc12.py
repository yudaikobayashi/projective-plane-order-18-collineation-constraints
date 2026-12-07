r"""Independent CNF encoder (o5rcheck) for the n=12 / Fano analogue of the exterior-line word code F.
16 words x[E][L] in F2^7; each column has exactly 8 ones; pairwise agreement a <= 5;
per-word profile (#partners with a = k, k=0..5) in the 32 profiles of types.py (own enumeration);
pair tables: for L<L', #{E : x_EL = 1, x_EL' = 1} = t with all four cells <= 5 (with 8/8 columns: t in {3,4,5}).
No pysat: own totalizer (both directions), own lex encoding.
Symmetry breaking: word 0 = all-zero; rows strictly increasing lex; columns strictly increasing lex (double lex).
modes: real | nocap (drop pair-table bound) | notype (drop profile constraint) | plant:<file> (profiles from file)
usage: python -I enc12.py mode out.cnf [symbreak=dlex|row]"""
import sys, itertools, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ftypes import profiles

NW, NL = 16, 7


class CNF:
    def __init__(self):
        self.n = 0; self.cl = []

    def var(self):
        self.n += 1; return self.n

    def add(self, c):
        self.cl.append(list(c))


def totalizer(f, xs):
    """returns r[0..len(xs)] with r[0] = None (true), r[j] <-> sum(xs) >= j (both directions)."""
    if len(xs) == 1:
        return [None, xs[0]]
    h = len(xs) // 2
    a = totalizer(f, xs[:h]); b = totalizer(f, xs[h:])
    p, q = len(a) - 1, len(b) - 1
    r = [None] + [f.var() for _ in range(p + q)]
    for i in range(p + 1):
        for j in range(q + 1):
            # a>=i & b>=j -> r>=i+j
            if i + j >= 1:
                c = [r[i + j]]
                if i: c.append(-a[i])
                if j: c.append(-b[j])
                f.add(c)
            # a<i+1 & b<j+1 -> r<i+j+1
            if i + j + 1 <= p + q:
                c = [-r[i + j + 1]]
                if i + 1 <= p: c.append(a[i + 1])
                if j + 1 <= q: c.append(b[j + 1])
                f.add(c)
    return r


def eq_count(f, r, k, guard=None):
    """clauses forcing sum == k given totalizer outputs r (optionally guarded by literal guard)."""
    g = [] if guard is None else [-guard]
    n = len(r) - 1
    if k >= 1: f.add(g + [r[k]])
    if k + 1 <= n: f.add(g + [-r[k + 1]])


def lex_less(f, A, B):
    """A <_lex B strictly (bit vectors, MSB first)."""
    e = None  # prefix-equal literal; None = true
    for a, b in zip(A, B):
        c = [-a, b] + ([-e] if e else []); f.add(c)  # e -> a <= b
        e2 = f.var()
        base = [-e] if e else []
        f.add(base + [a, b, e2]); f.add(base + [-a, -b, e2])  # e & (a==b) -> e2
        e = e2
    f.add([-e])


def build(mode, symbreak='dlex'):
    f = CNF()
    x = [[f.var() for L in range(NL)] for E in range(NW)]
    for L in range(NL):
        r = totalizer(f, [x[E][L] for E in range(NW)]); eq_count(f, r, 8)
    # agreements
    eqk = {}
    for E, E2 in itertools.combinations(range(NW), 2):
        zs = []
        for L in range(NL):
            z = f.var(); a, b = x[E][L], x[E2][L]
            f.add([-z, -a, b]); f.add([-z, a, -b]); f.add([z, a, b]); f.add([z, -a, -b])
            zs.append(z)
        r = totalizer(f, zs)
        f.add([-r[6]])  # a <= 5
        for k in range(6):
            v = f.var()  # v <-> a == k
            if k >= 1: f.add([-v, r[k]])
            f.add([-v, -r[k + 1]])
            f.add([v] + ([-r[k]] if k >= 1 else []) + [r[k + 1]])
            eqk[E, E2, k] = eqk[E2, E, k] = v
    if mode != 'notype':
        if mode.startswith('plant:'):
            OK = set(tuple(map(int, l.split())) for l in open(mode[6:]) if l.strip())
        else:
            OK = profiles(NW - 1, True)
        for E in range(NW):
            cnt = [totalizer(f, [eqk[E, E2, k] for E2 in range(NW) if E2 != E]) for k in range(6)]
            sel = []
            for t in sorted(OK):
                s = f.var(); sel.append(s)
                for k in range(6): eq_count(f, cnt[k], t[k], guard=s)
            f.add(sel)
    if mode != 'nocap':
        for L, L2 in itertools.combinations(range(NL), 2):
            for y, y2 in itertools.product((0, 1), repeat=2):
                ws = []
                for E in range(NW):
                    u = x[E][L] if y else -x[E][L]; v = x[E][L2] if y2 else -x[E][L2]
                    w = f.var(); f.add([w, -u, -v]); f.add([-w, u]); f.add([-w, v]); ws.append(w)
                r = totalizer(f, ws); f.add([-r[6]])  # cell <= 5
    # symmetry breaking
    for L in range(NL): f.add([-x[0][L]])
    for E in range(NW - 1): lex_less(f, x[E], x[E + 1])
    if symbreak == 'dlex':
        for L in range(NL - 1):
            lex_less(f, [x[E][L] for E in range(NW)], [x[E][L + 1] for E in range(NW)])
    return f, x


if __name__ == '__main__':
    mode, out = sys.argv[1], sys.argv[2]
    sb = sys.argv[3] if len(sys.argv) > 3 else 'dlex'
    f, x = build(mode, sb)
    with open(out, 'w', newline='\n') as fo:
        fo.write('p cnf %d %d\n' % (f.n, len(f.cl)))
        for c in f.cl: fo.write(' '.join(map(str, c)) + ' 0\n')
    print(mode, sb, 'vars', f.n, 'clauses', len(f.cl))
