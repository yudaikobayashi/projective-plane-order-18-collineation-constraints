"""Second pass by SAT for the pairings that survive the first (cheap) C pass.
For each (cube, pairing) listed by cf.exe as SURVIVE with the cheap rows, solve the star model (planted.cnf_star:
rows A, B, and the given third rows; R1 all, R2 + disjointness for (A,B), (A,r), (B,r)) with A, B fixed by the cube,
the specific labels fixed and the SH pairs tied (x in column c of A <-> y in column c of B).  UNSAT = pairing dead.
usage: python -I survsat.py KIDX A B CHEAPROWS EXTRAROWS RUNTAG [OUT]   (EXTRAROWS tried one at a time, then all)"""
import sys, os, re, subprocess, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
import cfpy, planted
from pysat.solvers import Solver
kidx, A, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
cheap = [int(x) for x in sys.argv[4].split(',')]; extra = [] if sys.argv[5] == 'none' else [int(x) for x in sys.argv[5].split(',')]
tag = sys.argv[6]; out = sys.argv[7] if len(sys.argv) > 7 else None
K, Kstr = cfpy.getK(sys.argv[1])
Cx = cfpy.Ctx(K, A, B); LA = cfpy.skeletons(K[A], True); LB = cfpy.skeletons(K[B], False)
cubes = []
for f in sorted(os.listdir(os.path.join(HERE, os.environ.get('RUNSDIR', 'runs')))):
    if f.startswith(tag + '_w'):
        for l in open(os.path.join(HERE, os.environ.get('RUNSDIR', 'runs'), f)):
            w = l.split()
            if int(w[2]) > 0 or int(w[3]) > 0: cubes.append(w[0])
done = set()
if out and os.path.exists(out):
    for l in open(out):
        d = json.loads(l); done.add((d['cube'], d['pairing']))
units = []
for c in cubes:
    iA, iB = map(int, c.split(':'))
    res = subprocess.run([os.path.join(HERE, 'cf.exe'), Kstr, str(A), str(B), 'one', str(iA), str(iB), 'rows=' + ','.join(map(str, cheap))], capture_output=True, text=True).stdout
    for l in res.split('\n'):
        if 'SURVIVE' in l:
            t = int(re.match(r'pairing (\d+):', l).group(1))
            pairs = [(int(a), int(b)) for a, b in re.findall(r'\((\d+),(\d+)\)', l)]
            spec = [(int(j), int(a), int(b)) for j, a, b in re.findall(r'c(\d+)=(\d+)/(\d+)', l)]
            units.append((c, t, pairs, spec))
print('surviving pairings of the cheap pass:', len(units), flush=True)
sets = ([[r] for r in extra] + [extra]) if extra else [[]]   # 'none': positive control (cheap rows only, expect SAT)
solv = {}
for rs in sets:
    cl, V = planted.cnf_star(K, A, B, cheap + rs); solv[tuple(rs)] = (Solver(name='cadical195', bootstrap_with=cl), V)
act = 5 * 10 ** 6
sh = os.environ.get('SHARD')   # 'k/n': only units with index % n == k
for ui, (c, t, pairs, spec) in enumerate(units):
    if (c, t) in done: continue
    if sh and ui % int(sh.split('/')[1]) != int(sh.split('/')[0]): continue
    iA, iB = map(int, c.split(':')); rec = dict(cube=c, pairing=t, results={})
    for rs in sets:
        s, V = solv[tuple(rs)]; act += 1; t0 = time.time()
        assum = [V(x, A, j) for j, T in LA[iA].items() for x in T] + [V(x, B, j) for j, T in LB[iB].items() for x in T]
        for j, a, b in spec:
            if a: assum.append(V(a, A, j))
            if b: assum.append(V(b, B, j))
        for (x, y) in pairs:
            for cc in Cx.SH:
                s.add_clause([-act, -V(x, A, cc), V(y, B, cc)]); s.add_clause([-act, V(x, A, cc), -V(y, B, cc)])
        r = s.solve(assumptions=assum + [act]); s.add_clause([-act])
        rec['results'][','.join(map(str, rs))] = [int(r), round(time.time() - t0, 1)]
        if not r: break
    rec['dead'] = any(v[0] == 0 for v in rec['results'].values())
    print(json.dumps(rec), flush=True)
    if out: open(out, 'a').write(json.dumps(rec) + '\n')
