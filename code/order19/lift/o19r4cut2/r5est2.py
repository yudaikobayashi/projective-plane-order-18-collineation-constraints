"""time estimate per r_K = 5 class with cf2.exe sample mode (in-process): N random cubes, first pass rows = first NR of
the plan order.  usage: python -I r5est2.py N NR SEED W MAXCUBES -> r5/est.jsonl"""
import sys, os, json, subprocess, re
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
N, NR, seed, W, MAXC = map(int, sys.argv[1:6])
P = json.load(open(os.path.join(HERE, 'r5', 'plan.json')))
def est(p):
    try:
        r = subprocess.run([os.path.join(HERE, 'cf2.exe'), p['K'], str(p['A']), str(p['B']), 'sample', str(N), str(seed), 'rows=' + ','.join(map(str, p['rows'][:NR])), 'nodelim=3000000'], capture_output=True, text=True, timeout=1800).stdout
        m = re.search(r'sample (\d+) cubes pairings (\d+) survive (\d+) unknown (\d+) sec ([\d.]+)', r)
        n, pr, sv, uk, sec = int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4)), float(m.group(5))
        rec = dict(idx=p['idx'], cubes=p['cubes'], sh=p['sh'], rows=p['rows'][:NR], n=n, pairings=pr, surv=sv, unk=uk, sec=sec, est_cpu_s=round(sec / n * p['cubes']))
    except subprocess.TimeoutExpired:
        rec = dict(idx=p['idx'], cubes=p['cubes'], timeout=1800, est_cpu_s_min=round(1800 / N * p['cubes']))
    with open(os.path.join(HERE, 'r5', 'est.jsonl'), 'a') as f: f.write(json.dumps(rec) + '\n')
    return rec
todo = [p for p in P if p['cubes'] and p['cubes'] <= MAXC]
with ThreadPoolExecutor(W) as ex:
    for r in ex.map(est, todo): print(json.dumps(r), flush=True)
