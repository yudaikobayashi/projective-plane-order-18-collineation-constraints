"""progress of o19sub: python -I status.py"""
import os, json, glob, collections, re
H = os.path.dirname(os.path.abspath(__file__))
def jl(f):
    f = os.path.join(H, f); L = []
    if os.path.exists(f):
        for l in open(f):
            try: L.append(json.loads(l))
            except ValueError: pass
    return L
for f in sorted(glob.glob(os.path.join(H, 'q4_*.jsonl'))):
    L = jl(f); print(os.path.basename(f), 'units', len(L), 'star SAT', sum(d['star'][0] for d in L), 'full SAT', sum(d['full'][0] for d in L))
for f in sorted(glob.glob(os.path.join(H, 'q4h_*.jsonl'))):
    L = jl(f); print(os.path.basename(f), 'units', len(L), dict(collections.Counter(d['res'] for d in L)), 'leafcap hit', sum(d['leafcap_hit'] for d in L))
for f in sorted(glob.glob(os.path.join(H, 'q4c_*.jsonl'))):
    L = jl(f); print(os.path.basename(f), 'units', len(L), dict(collections.Counter(d['res'].split()[0] for d in L)))
for f in sorted(glob.glob(os.path.join(H, 'satdirect_*.jsonl'))):
    for d in jl(f): print(os.path.basename(f), d['res'], d['sec'])
total = 4912 * 88320
tags = sorted(set(os.path.basename(f).split('_w')[0] for f in glob.glob(os.path.join(H, 'runs', 's*_w*.txt'))))
for t in tags:
    done = 0; pr = 0; surv = set(); unk = 0; fin = 0; W = len(glob.glob(os.path.join(H, 'runs', f'{t}_w*.txt')))
    for f in glob.glob(os.path.join(H, 'runs', f'{t}_w*.txt')):
        last = -1; seen = {}
        for l in open(f):
            if l.startswith('#ckpt'): last = int(l.split()[1])
            elif l.startswith('#done'): fin += 1
            else:
                w = l.split()
                if len(w) >= 4 and l.endswith("\n") and all(x.isdigit() for x in w[1:4]) and re.fullmatch(r"\d+:\d+", w[0]): seen[w[0]] = w
        done += (last // W + 1) if last >= 0 else 0
        pr += sum(int(w[1]) for w in seen.values()); surv |= {c for c, w in seen.items() if int(w[2]) > 0}; unk += sum(int(w[3]) for w in seen.values())
    print(f'{t}: cubes ~{done}/{total} ({100 * done / total:.2f}%), pairings {pr}, cubes with star survivors {len(surv)}, unknown {unk}, workers finished {fin}/{W}')
d = os.path.join(H, 'runs', 'done.txt')
if os.path.exists(d): print(open(d).read())
