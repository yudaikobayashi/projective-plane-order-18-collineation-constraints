"""Q (4-row sub-configuration of r4#2 etc.): full 4-row lift on the 42 star survivors (adds R2 + disjointness between the two cheap rows).
usage: python -I q4full.py KIDX A B r1,r2 TAG OUT"""
import sys, os, re, subprocess, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); C2 = os.path.join(HERE, '..', 'o19r4cut2')
sys.path.insert(0, C2); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
import cfpy, subcnf
from pysat.solvers import Solver
kidx, A, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); cheap = [int(x) for x in sys.argv[4].split(',')]; tag = sys.argv[5]; out = sys.argv[6]
if kidx.startswith('sub4:'):   # o19sub 4-row sub-configuration (rows 0..3, zero padding)
    import json as _j, mkK; _key = list(_j.load(open(os.path.join(HERE, 'sub4.json'))))[int(kidx[5:])]
    Kstr = mkK.fakeK(mkK.rows_of(_key)); K = [list(map(int, r)) for r in Kstr.split(',')]
else: K, Kstr = cfpy.getK(kidx)
SH = [j for j in range(17) if K[A][j] == 1 and K[B][j] == 1]; LA = cfpy.skeletons(K[A], True); LB = cfpy.skeletons(K[B], False)
RUNS = os.environ.get('RUNSABS') or os.path.join(C2, os.environ.get('RUNSDIR', 'runs'))
def _ok(l):   # robust: skip checkpoints and any partial line left by an interrupted writer
    w = l.split()
    if l.startswith('#') or len(w) < 4 or not all(x.isdigit() for x in w[1:4]) or not __import__('re').fullmatch(r'\d+:\d+', w[0]): return False
    return int(w[2]) > 0 or int(w[3]) > 0
cubes = sorted(set(l.split()[0] for f in sorted(os.listdir(RUNS)) if f.startswith(tag + '_w') for l in open(os.path.join(RUNS, f)) if _ok(l)))
units = []
for c in cubes:
    iA, iB = map(int, c.split(':'))
    res = subprocess.run([os.path.join(C2, 'cf.exe'), Kstr, str(A), str(B), 'one', str(iA), str(iB), 'rows=' + ','.join(map(str, cheap))], capture_output=True, text=True).stdout
    for l in res.split('\n'):
        if 'SURVIVE' in l:
            t = int(re.match(r'pairing (\d+):', l).group(1))
            pairs = [(int(a), int(b)) for a, b in re.findall(r'\((\d+),(\d+)\)', l)]
            spec = [(int(j), int(a), int(b)) for j, a, b in re.findall(r'c(\d+)=(\d+)/(\d+)', l)]
            units.append((c, t, pairs, spec))
print('units', len(units), flush=True)
done = set((json.loads(l)['cube'], json.loads(l)['pairing']) for l in open(out)) if os.path.exists(out) else set()
for mode in ('star', 'full'):
    pass
cl, V, _ = subcnf.cnf_full(K, [A, B] + cheap)
if os.environ.get('COLSYM'):   # [proved] identical columns with no fixed content (A, B values <= 1) are interchangeable: sort them
    cl += subcnf.colsym_clauses(K, [A, B] + cheap, V, onlycols=[j for j in range(17) if K[A][j] <= 1 and K[B][j] <= 1])
starl = [(A, B)] + [(A, r) for r in cheap] + [(B, r) for r in cheap]
cls, Vs, _ = subcnf.cnf_full(K, [A, B] + cheap, links=starl)
S = {'full': (Solver(name='cadical195', bootstrap_with=cl), V), 'star': (Solver(name='cadical195', bootstrap_with=cls), Vs)}
MODES = ('star', 'full')
if os.environ.get('ABLATE'):   # full minus R2(r1,r2) / full minus disjointness(r1,r2)
    allp = list(__import__('itertools').combinations([A, B] + cheap, 2))
    c1, V1, _ = subcnf.cnf_full(K, [A, B] + cheap, dlinks=allp, rlinks=starl); c2, V2, _ = subcnf.cnf_full(K, [A, B] + cheap, dlinks=starl, rlinks=allp)
    S = {'noR2rr': (Solver(name='cadical195', bootstrap_with=c1), V1), 'nodisjrr': (Solver(name='cadical195', bootstrap_with=c2), V2)}; MODES = ('noR2rr', 'nodisjrr')
act = 10 ** 7
for (c, t, pairs, spec) in units:
    if (c, t) in done: continue
    iA, iB = map(int, c.split(':')); rec = dict(cube=c, pairing=t)
    for mode in MODES:
        s, V = S[mode]; act += 1; t0 = time.time()
        assum = [V(x, A, j) for j, T in LA[iA].items() for x in T] + [V(x, B, j) for j, T in LB[iB].items() for x in T]
        for j, a, b in spec:
            if a: assum.append(V(a, A, j))
            if b: assum.append(V(b, B, j))
        for (x, y) in pairs:
            for cc in SH:
                s.add_clause([-act, -V(x, A, cc), V(y, B, cc)]); s.add_clause([-act, V(x, A, cc), -V(y, B, cc)])
        r = s.solve(assumptions=assum + [act]); s.add_clause([-act])
        rec[mode] = [int(r), round(time.time() - t0, 1)]
    print(json.dumps(rec), flush=True)
    open(out, 'a').write(json.dumps(rec) + '\n')
