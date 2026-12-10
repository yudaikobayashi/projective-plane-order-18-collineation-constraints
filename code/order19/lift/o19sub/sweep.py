"""Run sub.exe on every sub-configuration key of subK.json (k rows), resumable.  usage: python -I sweep.py k OUT nodelim [W] [maxkeys]"""
import sys, os, json, subprocess
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
k, out, nl = int(sys.argv[1]), sys.argv[2], sys.argv[3]; W = int(sys.argv[4]) if len(sys.argv) > 4 else 1
mx = int(sys.argv[5]) if len(sys.argv) > 5 else 10 ** 9
occ = json.load(open(os.path.join(HERE, f'sub{k}.json')))
done = set(json.loads(l)['key'] for l in open(out)) if os.path.exists(out) else set()
keys = [kk for kk in list(occ)[:mx] if kk not in done]
def rows(key):
    cols = key.split('|'); return ','.join(''.join(c[a] for c in cols) for a in range(k))
def job(kk):
    r = subprocess.run([os.path.join(HERE, 'sub.exe'), rows(kk), f'nodelim={nl}'], capture_output=True, text=True).stdout.strip()
    rec = dict(key=kk, n=len(occ[kk]), res=r)
    with open(out, 'a') as f: f.write(json.dumps(rec) + '\n')
    return rec
with ThreadPoolExecutor(W) as ex:
    for r in ex.map(job, keys): pass
