"""Independent SAT check of the 3-row existence (rows A, B, r): pysat CaDiCaL, direct encoding of R1 (rows A,B,r),
R2 (all three pairs), column disjointness, cell sizes.  Rows A, B: big cells and the specific 1-labels fixed, the SH
pairs (x,y) tied together (x in column c of A <-> y in column c of B, c in SH; column of the pair free).
Compares with cf.exe root existence (dump).  usage: python -I satunit.py KIDX A B ROWS N SEED [OUT]
Positive units (exists = 1) are oversampled: all of them in the sampled cubes are checked, plus random negatives."""
import sys, os, re, random, subprocess, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cfpy
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
p = 19; X = range(1, p); M = 17


def cnf(K, R):
    pool = IDPool(); cl = []
    V = lambda x, a, j: pool.id(('P', x, a, j))
    def eq(lits, n): cl.extend(CardEnc.equals(lits=lits, bound=n, vpool=pool, encoding=EncType.seqcounter).clauses)
    for a in R:
        for x in X: eq([V(x, a, j) for j in range(M) if K[a][j]], 1)
        for j in range(M):
            if K[a][j]: eq([V(x, a, j) for x in X], K[a][j])
    for x in X:
        for j in range(M):
            rr = [a for a in R if K[a][j]]
            for u in range(len(rr)):
                for w in range(u + 1, len(rr)): cl.append([-V(x, rr[u], j), -V(x, rr[w], j)])
    for a in R:
        for b in R:
            if a > b: continue
            for d in (range(1, (p - 1) // 2 + 1) if a == b else X):
                W = []
                for x in X:
                    y = (x + d) % p
                    if y == 0: continue
                    for j in range(M):
                        if K[a][j] and K[b][j] and (a != b or K[a][j] >= 2):
                            w = pool.id(('W', a, b, d, x, j)); W.append(w)
                            cl += [[-w, V(x, a, j)], [-w, V(y, b, j)], [w, -V(x, a, j), -V(y, b, j)]]
                eq(W, 1)
    return cl, V


if __name__ == '__main__':
    kidx, A, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); rows = [int(x) for x in sys.argv[4].split(',')]
    N, seed = int(sys.argv[5]), int(sys.argv[6]); out = sys.argv[7] if len(sys.argv) > 7 else None
    K, Kstr = cfpy.getK(sys.argv[1])
    Cx = cfpy.Ctx(K, A, B); LA = cfpy.skeletons(K[A], True); LB = cfpy.skeletons(K[B], False)
    solvers = {}
    for r in rows:
        cl, V = cnf(K, [A, B, r]); solvers[r] = (Solver(name='cadical195', bootstrap_with=cl), V)
        for (x, y) in []: pass
    rnd = random.Random(seed); agree = dis = npos = nneg = 0
    for _ in range(N):
        iA, iB = rnd.randrange(len(LA)), rnd.randrange(len(LB))
        res = subprocess.run([os.path.join(HERE, os.environ.get('CFEXE', 'cf.exe')), Kstr, str(A), str(B), 'one', str(iA), str(iB), 'rows=' + ','.join(map(str, rows)), 'dump'], capture_output=True, text=True).stdout.split('\n')
        units = []; root = None
        for l in res:
            if l.startswith('  root:'): root = {int(m.group(1)): int(m.group(2)) for m in re.finditer(r'r(\d+)=(\d)', l)}
            elif l.startswith('pairing'):
                pairs = [(int(a), int(b)) for a, b in re.findall(r'\((\d+),(\d+)\)', l)]
                spec = [(int(j), int(a), int(b)) for j, a, b in re.findall(r'c(\d+)=(\d+)/(\d+)', l)]
                for r in rows: units.append((pairs, spec, r, root[r]))
        pos = [u for u in units if u[3]]; neg = [u for u in units if not u[3]]
        rnd.shuffle(neg)
        for pairs, spec, r, ex in pos + neg[:3]:
            s, V = solvers[r]
            assum = []
            for j, T in LA[iA].items(): assum += [V(x, A, j) for x in T]
            for j, T in LB[iB].items(): assum += [V(x, B, j) for x in T]
            for j, a, b in spec:
                if a: assum.append(V(a, A, j))
                if b: assum.append(V(b, B, j))
            # tie the SH pairs: column of x in A = column of y in B (selector-free: add as clauses under a fresh activation literal)
            act = s.nof_vars() + 1 if hasattr(s, 'nof_vars') else None
            act = max(abs(l) for c in [[1]] for l in c) if act is None else act
            act = 10 ** 6 + len(assum) + rnd.randrange(10 ** 6)
            for (x, y) in pairs:
                for c in Cx.SH:
                    s.add_clause([-act, -V(x, A, c), V(y, B, c)]); s.add_clause([-act, V(x, A, c), -V(y, B, c)])
            sat = s.solve(assumptions=assum + [act])
            s.add_clause([-act])
            ok = int(sat) == ex; agree += ok; dis += (not ok); npos += ex; nneg += (not ex)
            if not ok: print('DISAGREE', iA, iB, r, pairs, spec, 'cf', ex, 'sat', sat, flush=True)
    rr = dict(kidx=kidx, rows=rows, cubes=N, units=agree + dis, agree=agree, disagree=dis, positive=npos, negative=nneg)
    print(json.dumps(rr), flush=True)
    if out: open(out, 'a').write(json.dumps(rr) + '\n')
