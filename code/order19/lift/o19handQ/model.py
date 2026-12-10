"""Independent SAT model of Q (rows r1,r2,A,B) with A,B fixed from a survivor; selectors on R2(r1,r2) per difference."""
import json, itertools, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import _prio; _prio.below_normal()
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
p = 19; Z = range(1, p)
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'surv42.json')))
Kfull = D['K']; ROWS = [13, 14, 15, 16]; K = [Kfull[r] for r in ROWS]; NC = 17
def build(u, sel_rr=True, extra_pairs=None, fixA=True):
    pool = IDPool(); cl = []
    V = lambda r, x, j: pool.id(('v', r, x, j))
    for r in range(4):
        for x in Z:
            lits = [V(r, x, j) for j in range(NC) if K[r][j] > 0]
            cl += CardEnc.equals(lits, 1, vpool=pool, encoding=EncType.pairwise).clauses
            for j in range(NC):
                if K[r][j] == 0: cl.append([-V(r, x, j)])
        for j in range(NC):
            if K[r][j] > 0:
                cl += CardEnc.equals([V(r, x, j) for x in Z], K[r][j], vpool=pool, encoding=EncType.seqcounter).clauses
    sel = {}
    def amo_pair(a, b, s=None):   # R2(a,b) incl. d=0 (disjointness); a==b -> R1
        for d in range(p):
            if a == b and d == 0: continue
            ts = []
            for x in Z:
                y = (x + d) % p
                if y == 0: continue
                t = pool.id(('t', a, b, x, d)); ts.append(t)
                for j in range(NC):
                    if K[a][j] and K[b][j]: cl.append([-V(a, x, j), -V(b, y, j), t])
            enc = CardEnc.atmost(ts, 1, vpool=pool, encoding=EncType.seqcounter).clauses
            if s is not None:
                sd = pool.id(('sel', d)); sel[d] = sd; enc = [c + [-sd] for c in enc]
            cl.extend(enc)
    for r in range(4): amo_pair(r, r)
    for a, b in itertools.combinations(range(4), 2):
        amo_pair(a, b, s=True if (sel_rr and (a, b) == (0, 1)) else None)
    # fix A (row 2), B (row 3)
    assum = []
    if fixA:
        for j, T in u['A'].items():
            for x in T: assum.append(V(2, x, int(j)))
        for j, T in u['B'].items():
            for x in T: assum.append(V(3, x, int(j)))
        for j, a, b in u['spec']:
            if a: assum.append(V(2, a, j))
            if b: assum.append(V(3, b, j))
        SH = [j for j in range(NC) if K[2][j] == 1 and K[3][j] == 1]
        for (x, y) in u['pairs']:
            for c in SH:
                cl.append([-V(2, x, c), V(3, y, c)]); cl.append([V(2, x, c), -V(3, y, c)])
    return cl, V, sel, assum, pool
if __name__ == '__main__':
    res = []
    for i, u in enumerate(D['units']):
        cl, V, sel, assum, pool = build(u)
        s = Solver(name='cadical195', bootstrap_with=cl)
        full = s.solve(assumptions=assum + list(sel.values()))
        none = s.solve(assumptions=assum)
        # core of selectors (deletion-minimal)
        core = None
        if not full:
            cur = list(sel.keys())
            s.solve(assumptions=assum + [sel[d] for d in cur]); c = set(s.get_core() or []); cur = [d for d in cur if sel[d] in c]
            for d in list(cur):
                trial = [e for e in cur if e != d]
                if not s.solve(assumptions=assum + [sel[e] for e in trial]):
                    c = set(s.get_core()); cur = [e for e in trial if sel[e] in c]
            core = sorted(cur)
        print(i, 'full', full, 'noRR', none, 'core', core, flush=True); res.append(dict(i=i, full=full, none=none, core=core))
    json.dump(res, open('cores.json', 'w'))
