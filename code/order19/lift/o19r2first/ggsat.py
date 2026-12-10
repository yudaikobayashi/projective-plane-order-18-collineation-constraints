"""Independent SAT check of gg.exe pair solutions (no code shared with gg.c; CNF = o19sub/subcnf.cnf_full, pysat CaDiCaL).
Rows A, B are fixed up to the column assignment inside each group: item i of group g goes to exactly one column of the
group (bijection), and every label of the item is in that column.  Other rows are free.
usage: python -I ggsat.py KSTRING A B ROWS MODE INFILE OUT [T] [p=19]
  MODE star: R2 only on (A,B), (A,r), (B,r) (= the C star condition); full: R2 + disjointness on every pair of rows.
  INFILE: lines 'SURV g0:..' / 'PAIR g0:..' (gg.exe output); each line is one unit."""
import sys, os, re, json, time, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, os.path.join(HERE, '..', 'o19sub'))
import _prio; _prio.below_normal()
import subcnf
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
Ks, A, B, rows, mode, inf, outf = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), [int(x) for x in sys.argv[4].split(',') if x], sys.argv[5], sys.argv[6], sys.argv[7]
p = 19
for a in sys.argv[8:]:
    if a.startswith('p='): p = int(a[2:])
subcnf.p = p; subcnf.X = range(1, p)
M = p - 2
K = [list(map(int, r)) for r in Ks.split(',')]
K = [r + [0] * (M - len(r)) for r in K] + [[0] * M for _ in range(M - len(K))]
if 'T' in sys.argv[8:]: K = [list(c) for c in zip(*K)]
grp = []; cols = {}
for j in range(M):
    t = (K[A][j], K[B][j])
    if t == (0, 0): continue
    if t not in grp: grp.append(t)
    cols.setdefault(grp.index(t), []).append(j)
R = [A, B] + rows
if mode == 'star': links = [(A, B)] + [(A, r) for r in rows] + [(B, r) for r in rows]
else: links = list(itertools.combinations(R, 2))
cl, V, pool = subcnf.cnf_full(K, R, links=links)
def parse(line):
    d = {}
    for gi, body in re.findall(r'g(\d+):(\S*)', line):
        d[int(gi)] = [([int(x) for x in it.split('/')[0].split('.') if x], [int(x) for x in it.split('/')[1].split('.') if x]) for it in body.split('|')]
    return d
units = [(l.split()[0], parse(l)) for l in open(inf) if l.startswith(('SURV', 'PAIR', 'UNK'))]
done = set(json.loads(l)['i'] for l in open(outf)) if os.path.exists(outf) else set()
for ui, (tag, d) in enumerate(units):
    if ui in done: continue
    c2 = list(cl); pl = pool
    for g, items in d.items():
        cs = cols[g]
        Z = [[pl.id(('Z', ui, g, i, c)) for c in cs] for i in range(len(items))]
        for i in range(len(items)): c2 += CardEnc.equals(lits=Z[i], bound=1, vpool=pl, encoding=EncType.pairwise).clauses
        for ci in range(len(cs)): c2 += CardEnc.equals(lits=[Z[i][ci] for i in range(len(items))], bound=1, vpool=pl, encoding=EncType.pairwise).clauses
        for i, (ia, ib) in enumerate(items):
            for ci, c in enumerate(cs):
                for x in ia: c2 += [[-Z[i][ci], V(x, A, c)], [Z[i][ci], -V(x, A, c)]]
                for y in ib: c2 += [[-Z[i][ci], V(y, B, c)], [Z[i][ci], -V(y, B, c)]]
    t0 = time.time(); s = Solver(name='cadical195', bootstrap_with=c2); r = s.solve(); s.delete()
    rec = dict(i=ui, tag=tag, mode=mode, sat=int(r), sec=round(time.time() - t0, 1))
    print(json.dumps(rec), flush=True); open(outf, 'a').write(json.dumps(rec) + '\n')
