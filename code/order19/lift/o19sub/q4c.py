"""C (sub.exe, generic exact-cover DFS + explicit enumeration of the pair-to-column assignment) on the star survivors:
full k-row lift of rows [A, B] + ROWS with A, B fixed by the cube and the pairing.  Independent of cf.c's row check and of SAT.
usage: python -I q4c.py KIDX A B r1,r2[,...] TAG OUT [nodelim]"""
import sys, os, re, subprocess, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); C2 = os.path.join(HERE, '..', 'o19r4cut2')
sys.path.insert(0, C2); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
import cfpy
kidx, A, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); extra = [int(x) for x in sys.argv[4].split(',')]; tag = sys.argv[5]; out = sys.argv[6]
nl = sys.argv[7] if len(sys.argv) > 7 else '2000000000'
cheap = extra[:2]
if kidx.startswith('sub4:'):   # o19sub 4-row sub-configuration (rows 0..3, zero padding)
    import json as _j, mkK; _key = list(_j.load(open(os.path.join(HERE, 'sub4.json'))))[int(kidx[5:])]
    Kstr = mkK.fakeK(mkK.rows_of(_key)); K = [list(map(int, r)) for r in Kstr.split(',')]
else: K, Kstr = cfpy.getK(kidx)
LA = cfpy.skeletons(K[A], True); LB = cfpy.skeletons(K[B], False)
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
rows = ','.join(''.join(map(str, K[r])) for r in [A, B] + extra)
for (c, t, pairs, spec) in units:
    if (c, t) in done: continue
    iA, iB = map(int, c.split(':'))
    fx = [f'0:{j}:' + ','.join(map(str, sorted(T))) for j, T in LA[iA].items()] + [f'1:{j}:' + ','.join(map(str, sorted(T))) for j, T in LB[iB].items()]
    fx += [f'0:{j}:{a}' for j, a, b in spec if a] + [f'1:{j}:{b}' for j, a, b in spec if b]
    t0 = time.time()
    r = subprocess.run([os.path.join(HERE, 'sub.exe'), rows, 'fix=' + ';'.join(fx), os.environ.get('PAIRMODE', 'pairs') + '=0,1:' + ','.join(f'{x}/{y}' for x, y in pairs), f'nodelim={nl}'], capture_output=True, text=True)
    rec = dict(cube=c, pairing=t, res=r.stdout.strip(), sig=r.stderr.strip(), sec=round(time.time() - t0, 1))
    print(json.dumps(rec), flush=True)
    open(out, 'a').write(json.dumps(rec) + '\n')
