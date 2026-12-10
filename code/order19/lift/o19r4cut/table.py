import json, glob
def load(f, key='sec'):
    d = {}
    for l in open(f):
        r = json.loads(l)
        if 'err' in r: d[f"{r['i']}:{r['k']}"] = ('R2', 0.0); continue
        st = r.get('status') or ('UNSAT' if r['done'] == r['n'] and all(x == 'False' for x in r['res']) else 'UNKNOWN')
        d[f"{r['i']}:{r['k']}"] = (st, r['sec'])
    return d
old = load('../gap/runs/r4_0_noSB/done.jsonl'); ordd = load('runs/p29_ord/done.jsonl')
op = load('runs/p29_op/done.jsonl') if glob.glob('runs/p29_op/done.jsonl') else {}
isp = load('is_panel.jsonl')
for f in glob.glob('is_[0-9]*.log'):
    try: isp.update(load(f))
    except Exception: pass
r2 = {}
for f in glob.glob('r2pair_*.txt'):
    for l in open(f): c, n = l.split(); r2[c] = int(n)
pan = open('panel29.txt').read().strip().split(',')
print('cube      N   base(old)       ord          ord+pair      isplit(ord,pysat)')
S = {'b': 0, 'o': 0, 'op': 0, 'is': 0}
for c in pan:
    f = lambda d: f"{d[c][0][:5]:5s}{d[c][1]:7.1f}" if c in d else '   -        '
    print(f"{c:8s} {r2.get(c, -1):3d}  {f(old)}  {f(ordd)}  {f(op)}  {f(isp)}")
    for key, d in (('b', old), ('o', ordd), ('op', op), ('is', isp)):
        if c in d: S[key] += d[c][1]
print('sums (only rows present):', {k: round(v) for k, v in S.items()})
