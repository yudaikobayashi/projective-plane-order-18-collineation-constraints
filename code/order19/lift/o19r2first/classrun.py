"""Probe the GG pipeline on one r_K = 6 class: best pair by est.py, star rows ordered by a per-row probe, then a random
sample of outer skeletons -> extrapolated cost.  usage: python -I classrun.py CLASS NSAMPLE [probeN] [EXE]"""
import sys, os, json, subprocess, re, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
ci = int(sys.argv[1]); NS = int(sys.argv[2]); NP = int(sys.argv[3]) if len(sys.argv) > 3 else 4
EXE = os.path.join(HERE, sys.argv[4] if len(sys.argv) > 4 else 'ggy.exe')
PH = sys.argv[5] if len(sys.argv) > 5 else 'ph4'
Kstr = open(os.path.join(HERE, '..', 'o19rK6', 'K_r6_open.txt')).read().split('\n')[ci].split()[0]
est = None
for l in open(os.path.join(HERE, 'est_r6.jsonl')):
    d = json.loads(l)
    if d['c'] == ci: est = d; break
g = est['gg']; side, A, B = g[1], g[2], g[3]
args0 = [EXE, Kstr, str(A), str(B), 'orun', PH, 'nodelim=3000000'] + (['T'] if side == 'T' else [])
others = [r for r in range(17) if r not in (A, B)]
def run(rows, extra, timeout=None):
    t0 = time.time()
    try: r = subprocess.run(args0 + ['rows=' + ','.join(map(str, rows))] + extra, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired: return '', '', None
    return r.stdout, r.stderr, time.time() - t0
# per-row probe on NP random outer skeletons
probe = {}
for r in others:
    out, err, sec = run([r], [f'sample={NP},7'], timeout=120)
    if sec is None: probe[r] = (1, 1, 1e9); continue
    m = re.search(r'DONE pairs (\d+) .* survive (\d+)', out)
    probe[r] = (int(m.group(1)), int(m.group(2)), sec)
order = sorted(others, key=lambda r: (probe[r][1] / max(probe[r][0], 1) + 1e-3) * probe[r][2])
hdr = re.search(r'groups.*', run([], ['sample=1,1'])[1]).group(0)
print(json.dumps(dict(cls=ci, pair=[side, A, B], est=g[0], groups=hdr, probe=probe, order=order)), flush=True)
out, err, sec = run(order, [f'sample={NS},11'])
nsl = int(re.search(r'outer A skeletons .*: (\d+)', err).group(1))
m = re.search(r'DONE pairs (\d+) nodes1 (\d+) survive (\d+) unknown (\d+) .* kill:(.*)', out)
pairs, surv, unk = int(m.group(1)), int(m.group(3)), int(m.group(4))
res = dict(cls=ci, nouter=nsl, sample=NS, pairs=pairs, surv=surv, unk=unk, sec=round(sec, 1),
           est_pairs_total=pairs / NS * nsl, est_sec_total=sec / NS * nsl, kill=m.group(5).strip())
print(json.dumps(res), flush=True)
open(os.path.join(HERE, 'classprobe.jsonl'), 'a').write(json.dumps(dict(probe=dict(pair=[side, A, B], order=order), **res)) + '\n')
