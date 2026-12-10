"""Planted positive control for the whole pipeline (pairing + rows + sigma join).
SAT (pysat CaDiCaL) finds a star configuration: rows A, B, r1, r2 with R1 for all, R2 and column disjointness for the
pairs (A,B), (A,ri), (B,ri) only (no condition between r1 and r2) -- exactly what cf.c tests.  The solution's skeletons
of A, B are given to cf.exe (spec mode, no canonical form needed); the pairing of the solution must SURVIVE.
usage: python -I planted.py KIDX A B r1,r2 NSOL [OUT]"""
import sys, os, re, subprocess, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cfpy
from pysat.solvers import Solver
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
p = 19; X = range(1, p); M = 17


def cnf_star(K, A, B, extra):
    R = [A, B] + extra
    pool = IDPool(); cl = []
    V = lambda x, a, j: pool.id(('P', x, a, j))
    def eq(lits, n): cl.extend(CardEnc.equals(lits=lits, bound=n, vpool=pool, encoding=EncType.seqcounter).clauses)
    links = [(A, B)] + [(A, r) for r in extra] + [(B, r) for r in extra]
    for a in R:
        for x in X: eq([V(x, a, j) for j in range(M) if K[a][j]], 1)
        for j in range(M):
            if K[a][j]: eq([V(x, a, j) for x in X], K[a][j])
    for x in X:
        for j in range(M):
            for a, b in links:
                if K[a][j] and K[b][j]: cl.append([-V(x, a, j), -V(x, b, j)])
    for a, b in [(a, a) for a in R] + links:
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
    kidx, A, B = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); extra = [int(x) for x in sys.argv[4].split(',')]
    nsol = int(sys.argv[5]); out = sys.argv[6] if len(sys.argv) > 6 else None
    K = cfpy.readK(os.path.join(HERE, '..', 'o19rK', 'K_r4_all.txt'), kidx)
    Kstr = open(os.path.join(HERE, '..', 'o19rK', 'K_r4_all.txt')).read().split('\n')[kidx].split()[1]
    cl, V = cnf_star(K, A, B, extra)
    s = Solver(name='cadical195', bootstrap_with=cl)
    found = ok = 0
    for it in range(nsol):
        t0 = time.time()
        if not s.solve(): print('no more star solutions'); break
        m = set(l for l in s.get_model() if l > 0)
        S = {(a, j): sorted(x for x in X if V(x, a, j) in m) for a in [A, B] + extra for j in range(M) if K[a][j]}
        spec = lambda a: ';'.join(f'{j}:' + ','.join(map(str, S[(a, j)])) for j in range(M) if K[a][j] >= 2)
        res = subprocess.run([os.path.join(HERE, 'cf.exe'), Kstr, str(A), str(B), 'spec', spec(A), spec(B), 'rows=' + ','.join(map(str, extra))], capture_output=True, text=True).stdout
        # the solution's pairing: SH pairs = (label of A, label of B) in each column where both are 1
        shp = sorted((S[(A, j)][0], S[(B, j)][0]) for j in range(M) if K[A][j] == 1 and K[B][j] == 1)
        hit = None
        for l in res.split('\n'):
            if l.startswith('pairing'):
                pairs = sorted((int(a), int(b)) for a, b in re.findall(r'\((\d+),(\d+)\)', l))
                if pairs == shp: hit = 'SURVIVE' in l
        found += 1; ok += bool(hit)
        print(f'sol {it}: A {spec(A)} | B {spec(B)} | pairing found {hit is not None} survive {hit} ({time.time() - t0:.1f}s)', flush=True)
        # block this (A,B) assignment
        s.add_clause([-V(x, a, j) for (a, j), xs in S.items() if a in (A, B) for x in xs])
    r = dict(kidx=kidx, A=A, B=B, rows=extra, solutions=found, survive=ok)
    print(json.dumps(r))
    if out: open(out, 'a').write(json.dumps(r) + '\n')
