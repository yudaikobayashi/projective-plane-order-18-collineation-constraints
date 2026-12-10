"""C second pass: every pairing that SURVIVEs the cheap rows is re-run with cheap rows + extra row(s), the cheap rows
checked at every sigma node and the extra rows at full sigma assignments (cheap=N).  Resumable (OUT), W workers, BelowNormal.
usage: python -I pass2.py KIDX A B CHEAPROWS EXTRAROWS(;-separated alternatives, tried in order) TAG OUT W [nocheap]
(nocheap: progressive sigma search, every listed row checked at every sigma node)"""
import sys, os, re, subprocess, json, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
kidx, A, B = sys.argv[1:4]; cheap = sys.argv[4]; alts = sys.argv[5].split(';'); tag, out, W = sys.argv[6], sys.argv[7], int(sys.argv[8]); usecheap = not (len(sys.argv) > 9 and sys.argv[9] == 'nocheap')
if kidx.startswith('r5:'):   # r_K = 5 class from r5/plan.json (K possibly transposed)
    Kstr = json.load(open(os.path.join(HERE, 'r5', 'plan.json')))[int(kidx[3:])]['K']
else:
    Kstr = open(os.path.join(HERE, '..', 'o19rK', 'K_r4_all.txt')).read().split('\n')[int(kidx)].split()[1]
EXE = os.path.join(HERE, os.environ.get('CFEXE', 'cf.exe'))
RUNS = os.path.join(HERE, os.environ.get('RUNSDIR', 'runs'))
cubes = [l.split()[0] for f in sorted(os.listdir(RUNS)) if f.startswith(tag + '_w') for l in open(os.path.join(RUNS, f)) if int(l.split()[2]) > 0 or int(l.split()[3]) > 0]
units = []
for c in cubes:
    iA, iB = c.split(':')
    res = subprocess.run([EXE, Kstr, A, B, 'one', iA, iB, 'rows=' + cheap], capture_output=True, text=True).stdout
    units += [(c, int(m.group(1))) for m in re.finditer(r'pairing (\d+):.*SURVIVE', res)]
done = set((json.loads(l)['cube'], json.loads(l)['pairing']) for l in open(out)) if os.path.exists(out) else set()
print('units', len(units), 'done', len(done), flush=True)
nc = len(cheap.split(','))
def job(u):
    c, t = u; iA, iB = c.split(':'); rec = dict(cube=c, pairing=t, tries=[])
    for alt in alts:
        t0 = time.time(); prog = alt.startswith('n:'); alt = alt[2:] if prog else alt   # 'n:' = progressive (no cheap split)
        res = subprocess.run([EXE, Kstr, A, B, 'one', iA, iB, f'pair={t}', f'rows={cheap},{alt}', (f'cheap={nc}' if usecheap and not prog else 'cheap=0'), ('nodelim=20000000' if prog else 'nodelim=200000000')], capture_output=True, text=True).stdout
        line = [l for l in res.split('\n') if l.startswith(f'pairing {t}:')][0]
        st = 'SURVIVE' if 'SURVIVE' in line else ('unknown' if 'unknown' in line else 'dead')
        rec['tries'].append([('n:' if prog else '') + alt, st, round(time.time() - t0, 1)])
        if st == 'dead': break
    rec['dead'] = rec['tries'][-1][1] == 'dead'
    with open(out, 'a') as f: f.write(json.dumps(rec) + '\n')
    return rec
with ThreadPoolExecutor(W) as ex:
    for r in ex.map(job, [u for u in units if u not in done]): print(json.dumps(r), flush=True)
