"""4-row sub-configurations of the 91 hard classes, by the cheapest cube count of a row pair inside them."""
import json, os, itertools, collections
HERE = os.path.dirname(os.path.abspath(__file__))
P = json.load(open(os.path.join(HERE, '..', 'o19r4cut2', 'r5', 'plan.json')))
easy = {p['idx'] for p in P if p['cubes'] == 56448}
hard = set(range(107)) - easy
can = {'43': 56, '333': 4912, '4222': 92016, '33222': 1612744}; al = {'43': 1008, '333': 88320, '4222': 1656288, '33222': 29029392}
def typ(r): return ''.join(sorted([c for c in r if c > '1'], reverse=True))
occ = json.load(open(os.path.join(HERE, 'sub4.json')))
res = []
for key, cls in occ.items():
    h = set(cls) & hard
    if not h: continue
    cols = key.split('|'); rows = [''.join(c[a] for c in cols) for a in range(4)]
    best = None
    for a, b in itertools.permutations(range(4), 2):
        ta, tb = typ(rows[a]), typ(rows[b])
        if ta in can and tb in al:
            n = can[ta] * al[tb]
            if best is None or n < best[0]: best = (n, a, b)
    if best: res.append((best[0], len(h), key, sorted(h), best[1], best[2]))
print('hard', len(hard))
for lim in (6e6, 1e8, 5e8):
    sel = [r for r in res if r[0] <= lim]; cov = set().union(*[set(r[3]) for r in sel]) if sel else set()
    print(f'cost<={lim:.0e}: subconfigs {len(sel)}, hard classes covered {len(cov)}')
res.sort(key=lambda r: (r[0], -r[1]))
json.dump(res, open(os.path.join(HERE, 'cheap4.json'), 'w'))
for r in res[:10]: print(r[0], r[1], r[2], r[3][:10], r[4], r[5])
cnt = collections.Counter(r[0] for r in res); print(sorted(cnt.items())[:6])
