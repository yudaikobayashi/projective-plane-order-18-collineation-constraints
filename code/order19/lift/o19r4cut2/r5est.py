"""time estimate per r_K = 5 class: N random cubes, first pass with the first NR rows of the plan order.
usage: python -I r5est.py N NR SEED W  -> r5/est.jsonl (one line per class)"""
import sys, os, json, random, subprocess, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
N, NR, seed, W = map(int, sys.argv[1:5])
P = json.load(open(os.path.join(HERE, 'r5', 'plan.json')))
can = {56448: (56, 1008), 4945920: (56, 88320)}
def est(p):
    rnd = random.Random(seed + p['idx']); nA, nB = can[p['cubes']]
    if p['cubes'] == 4945920:   # A = [4,3] canonical (56) x B = [3,3,3]; or A [3,3,3]? check via count
        out = subprocess.run([os.path.join(HERE, 'cf.exe'), p['K'], str(p['A']), str(p['B']), 'count'], capture_output=True, text=True).stdout.split()
        nA, nB = int(out[0]), int(out[1])
    tot = 0; npair = 0; surv = 0; unk = 0; tout = 0; ts = []
    for _ in range(N):
        iA, iB = rnd.randrange(nA), rnd.randrange(nB); t0 = time.time()
        try:
            r = subprocess.run([os.path.join(HERE, 'cf.exe'), p['K'], str(p['A']), str(p['B']), 'one', str(iA), str(iB), 'rows=' + ','.join(map(str, p['rows'][:NR])), 'nodelim=3000000'], capture_output=True, text=True, timeout=120).stdout
            l = [x for x in r.split('\n') if x.startswith('cube')][0].split()
            npair += int(l[3]); surv += int(l[5]); unk += int(l[7])
        except subprocess.TimeoutExpired: tout += 1
        ts.append(time.time() - t0)
    m = sum(ts) / len(ts)
    rec = dict(idx=p['idx'], cubes=p['cubes'], sh=p['sh'], rows=p['rows'][:NR], mean_s=round(m, 3), est_cpu_s=round(m * p['cubes']), pairings=npair, surv=surv, unk=unk, timeouts=tout)
    with open(os.path.join(HERE, 'r5', 'est.jsonl'), 'a') as f: f.write(json.dumps(rec) + '\n')
    return rec
todo = [p for p in P if p['cubes'] and p['cubes'] <= 4945920]
with ThreadPoolExecutor(W) as ex:
    for r in ex.map(est, todo): print(json.dumps(r), flush=True)
