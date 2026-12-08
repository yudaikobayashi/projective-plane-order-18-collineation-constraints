# compare v_<k>.jsonl (this implementation) with the first program's crit_<k>.jsonl; summary -> summary.json
import json, os
SRC = {41: 'c15heavy', 44: 'c15heavy', 79: 'c15heavy', 51: 'c15heavy', 75: 'c15heavy'}
summ = {}
for k, d in SRC.items():
    al = json.load(open(f'../{d}/alive_{k}.json'))
    V = {}; C = {}
    if os.path.exists(f'v_{k}.jsonl'):
        for l in open(f'v_{k}.jsonl'): r = json.loads(l); V[r['i']] = r
    for l in open(f'../{d}/crit_{k}.jsonl'): r = json.loads(l); C[r['i']] = r
    mism = []; mc = 0; sing = 0
    for i in al:
        if i not in V: continue
        for s in 'td':
            v = V[i][s]
            if 'corank' in v: sing += 1
            mc = max(mc, v['maxclique'])
            c = C[i][s]
            if (v.get('sets'), v.get('partitions'), v['maxclique']) != (c['sets'], c['partitions'], c['maxclique']): mism.append((i, s))
    summ[k] = dict(alive=len(al), checked=sum(1 for i in al if i in V), singular_sides=sing, max_clique=mc, mismatches=len(mism), first_mism=mism[:5])
    print(k, summ[k])
json.dump(summ, open('summary.json', 'w'), indent=1)
