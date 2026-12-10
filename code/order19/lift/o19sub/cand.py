import json, os, itertools, sys
HERE = os.path.dirname(os.path.abspath(__file__))
P = json.load(open(os.path.join(HERE, '..', 'o19r4cut2', 'r5', 'plan.json')))
easy = {p['idx'] for p in P if p['cubes'] == 56448}; hard = set(range(107)) - easy
can = {'43': 56, '333': 4912, '4222': 92016}; al = {'43': 1008, '333': 88320, '4222': 1656288}
def typ(r): return ''.join(sorted([c for c in r if c > '1'], reverse=True))
occ = json.load(open(os.path.join(HERE, 'sub4.json')))
out = []
for key, cls in occ.items():
    h = set(cls) & hard
    if len(h) < int(sys.argv[1]): continue
    cols = key.split('|'); rows = [''.join(c[a] for c in cols) for a in range(4)]
    for a, b in itertools.permutations(range(4), 2):
        ta, tb = typ(rows[a]), typ(rows[b])
        if ta not in can or tb not in al: continue
        n = can[ta] * al[tb]
        shared = sum(1 for c in cols if c[a] > '1' and c[b] > '1')
        grp = [c for c in cols if (c[a], c[b]) in (('1', '1'), ('1', '0'), ('0', '1'))]
        rest = [r for r in range(4) if r not in (a, b)]
        gbig = [sum(1 for c in grp if c[r] > '1') for r in rest]
        out.append(dict(key=key, n=len(h), cls=sorted(h), A=a, B=b, rest=rest, cubes=n, shared=shared, gbig=gbig, all=sorted(cls)))
out.sort(key=lambda d: (-d['n'], d['cubes'], sum(d['gbig'])))
json.dump(out, open(os.path.join(HERE, 'cand.json'), 'w'))
for d in out[:30]: print(d['n'], d['cubes'], d['A'], d['B'], d['rest'], d['shared'], d['gbig'], d['key'])
