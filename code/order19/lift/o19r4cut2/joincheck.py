"""Independent check of the sigma join: pairings where every cheap row is feasible on its own but cf.exe kills the
pairing in the join (deadAt 200) must be UNSAT in the star SAT model with all cheap rows (planted.cnf_star);
pairings that SURVIVE must be SAT.  usage: python -I joincheck.py KIDX A B CHEAPROWS NCUBES SEED [OUT]"""
import sys, os, re, random, subprocess, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
import cfpy, planted
from pysat.solvers import Solver
kidx, A, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); cheap = [int(x) for x in sys.argv[4].split(',')]
N, seed = int(sys.argv[5]), int(sys.argv[6]); out = sys.argv[7] if len(sys.argv) > 7 else None
K, Kstr = cfpy.getK(sys.argv[1])
Cx = cfpy.Ctx(K, A, B); LA = cfpy.skeletons(K[A], True); LB = cfpy.skeletons(K[B], False)
cl, V = planted.cnf_star(K, A, B, cheap); s = Solver(name='cadical195', bootstrap_with=cl)
rnd = random.Random(seed); act = 7 * 10 ** 6; agree = dis = nj = ns = 0; tt = []
for _ in range(N):
    iA, iB = rnd.randrange(len(LA)), rnd.randrange(len(LB))
    res = subprocess.run([os.path.join(HERE, os.environ.get('CFEXE', 'cf.exe')), Kstr, str(A), str(B), 'one', str(iA), str(iB), 'rows=' + ','.join(map(str, cheap))], capture_output=True, text=True).stdout
    for l in res.split('\n'):
        if not l.startswith('pairing') or not ('deadAt 200' in l or 'SURVIVE' in l): continue
        expect = 'SURVIVE' in l
        pairs = [(int(a), int(b)) for a, b in re.findall(r'\((\d+),(\d+)\)', l)]
        spec = [(int(j), int(a), int(b)) for j, a, b in re.findall(r'c(\d+)=(\d+)/(\d+)', l)]
        act += 1; t0 = time.time()
        assum = [V(x, A, j) for j, T in LA[iA].items() for x in T] + [V(x, B, j) for j, T in LB[iB].items() for x in T]
        for j, a, b in spec:
            if a: assum.append(V(a, A, j))
            if b: assum.append(V(b, B, j))
        for (x, y) in pairs:
            for cc in Cx.SH:
                s.add_clause([-act, -V(x, A, cc), V(y, B, cc)]); s.add_clause([-act, V(x, A, cc), -V(y, B, cc)])
        r = s.solve(assumptions=assum + [act]); s.add_clause([-act]); tt.append(time.time() - t0)
        ok = bool(r) == expect; agree += ok; dis += (not ok); nj += (not expect); ns += expect
        if not ok: print('DISAGREE', iA, iB, l[:120], 'sat', r, flush=True)
rec = dict(kidx=kidx, rows=cheap, cubes=N, join_killed_units=nj, survive_units=ns, agree=agree, disagree=dis, max_sat_s=round(max(tt), 1) if tt else 0)
print(json.dumps(rec), flush=True)
if out: open(out, 'a').write(json.dumps(rec) + '\n')
