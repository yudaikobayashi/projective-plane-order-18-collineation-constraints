"""Positive control on the real twin PG(2,16)/C17 (p = 17): run gg17.exe (outer-A, phase mode) on rows A, B with some
star rows and check that an image of the TRUE lift (under a multiplier) is among the survivors.
usage: python -I twin.py A B r1,r2,... [Kfile Sfile]"""
import sys, os, json, subprocess, re
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
R = os.path.join(HERE, '..', '..', 'agents', 'o19lift')
p = 17
A, B = int(sys.argv[1]), int(sys.argv[2]); rows = sys.argv[3]
K = [list(map(int, r)) for r in open(os.path.join(R, 'pgK_16.txt')).read().split()[0].split(';')]
S = json.load(open(os.path.join(R, 'pgS_16.txt')))
Kstr = ','.join(''.join(map(str, r)) for r in K)
aspec = ';'.join(f'{j}:' + ','.join(map(str, S[A][j])) for j in range(15) if len(S[A][j]) >= 2)
res = subprocess.run([os.path.join(HERE, 'gg17.exe'), Kstr, str(A), str(B), 'orun', os.environ.get('PH', 'ph'), 'rows=' + rows, 'Aspec=' + aspec], capture_output=True, text=True)
out = res.stdout
def parse(line):
    d = {}
    for gi, body in re.findall(r'g(\d+):(\S*)', line):
        items = []
        for it in body.split('|'):
            a, b = it.split('/')
            items.append((frozenset(int(x) for x in a.split('.') if x), frozenset(int(x) for x in b.split('.') if x)))
        d[int(gi)] = frozenset(items)
    return d
surv = [parse(l) for l in out.split('\n') if l.startswith('SURV')]
# groups as gg builds them: (K_A, K_B) in column order of first appearance
grp = []; colg = {}
for j in range(15):
    t = (K[A][j], K[B][j])
    if t == (0, 0): continue
    if t not in grp: grp.append(t)
    colg[j] = grp.index(t)
found = []
for u in range(1, p):
    img = {}
    for j, g in colg.items():
        img.setdefault(g, set()).add((frozenset(x * u % p for x in S[A][j]), frozenset(x * u % p for x in S[B][j])))
    img = {g: frozenset(v) for g, v in img.items()}
    if any(s == img for s in surv): found.append(u)
summ = re.search(r'DONE.*', out).group(0)
print(json.dumps(dict(A=A, B=B, rows=rows, survivors=len(surv), truth_found_for_multipliers=found, done=summ)))
open(os.path.join(HERE, 'twin.jsonl'), 'a').write(json.dumps(dict(ph=os.environ.get('PH', 'ph'), A=A, B=B, rows=rows, survivors=len(surv), truth_found=found, done=summ)) + '\n')
