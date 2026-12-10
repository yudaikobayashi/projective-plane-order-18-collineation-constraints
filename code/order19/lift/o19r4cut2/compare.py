"""cf.c (C, exact-cover) vs cfpy.py (Python, set enumeration): per random cube, the pairing sets and the root
existence of each listed third row must agree.  usage: python -I compare.py KIDX A B ROWS N SEED [OUT]"""
import sys, os, re, random, subprocess, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import cfpy
kidx, A, B = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); rows = [int(x) for x in sys.argv[4].split(',')]
N, seed = int(sys.argv[5]), int(sys.argv[6]); out = sys.argv[7] if len(sys.argv) > 7 else None
K, Kstr = cfpy.getK(sys.argv[1])
C = cfpy.Ctx(K, A, B); LA = cfpy.skeletons(K[A], True); LB = cfpy.skeletons(K[B], False)
rnd = random.Random(seed); agree = dis = pos = npair = 0
for _ in range(N):
    iA, iB = rnd.randrange(len(LA)), rnd.randrange(len(LB))
    res = subprocess.run([os.path.join(HERE, os.environ.get('CFEXE', 'cf.exe')), Kstr, str(A), str(B), 'one', str(iA), str(iB), 'rows=' + ','.join(map(str, rows)), 'dump'], capture_output=True, text=True).stdout.split('\n')
    cmap = {}; root = None
    for l in res:
        if l.startswith('  root:'):
            root = {int(m.group(1)): int(m.group(2)) for m in re.finditer(r'r(\d+)=(\d)', l)}
        elif l.startswith('pairing'):
            pairs = tuple(sorted((int(a), int(b)) for a, b in re.findall(r'\((\d+),(\d+)\)', l)))
            spec = []
            for j, a, b in re.findall(r'c(\d+)=(\d+)/(\d+)', l):
                spec.append((int(j), int(a) or int(b)))
            cmap[(tuple(sorted(spec)), pairs)] = tuple(root[r] for r in rows)
    pmap = {}
    for pr in C.pairings(LA[iA], LB[iB]):
        key = (tuple(sorted(pr[0] + pr[1])), pr[2])
        pmap[key] = tuple(int(C.exists(LA[iA], LB[iB], pr, r)) for r in rows)
    npair += len(pmap)
    if set(cmap) != set(pmap):
        dis += 1; print('PAIRING SET DIFFERS', iA, iB, len(cmap), len(pmap), flush=True); continue
    bad = [k for k in pmap if pmap[k] != cmap[k]]
    pos += sum(sum(v) for v in pmap.values())
    if bad: dis += 1; print('EXISTS DIFFERS', iA, iB, [(pmap[k], cmap[k]) for k in bad][:3], flush=True)
    else: agree += 1
r = dict(kidx=kidx, rows=rows, cubes=N, agree=agree, disagree=dis, pairings=npair, positive_row_units=pos)
print(json.dumps(r), flush=True)
if out: open(out, 'a').write(json.dumps(r) + '\n')
