"""run isplit.py over a cube list, W in parallel; append JSON lines to OUT.  usage: ispanel.py LIST OUT VARIANTS T W"""
import sys, subprocess, os
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
lst, out, v, T, W = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
cubes = [c for c in open(lst).read().replace('\n', ',').split(',') if c.strip()]
done = set()
if os.path.exists(out):
    import json
    for l in open(out):
        r = json.loads(l); done.add(f"{r['i']}:{r['k']}")
def job(c):
    r = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'isplit.py'), c, v, T], capture_output=True, text=True)
    line = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else '{"i":%s,"k":%s,"err":1}' % tuple(c.split(':'))
    with open(out, 'a') as f: f.write(line + '\n')
    return line
with ThreadPoolExecutor(W) as ex:
    for l in ex.map(job, [c for c in cubes if c not in done]): print(l, flush=True)
