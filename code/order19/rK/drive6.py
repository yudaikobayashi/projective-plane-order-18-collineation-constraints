"""Resumable parallel driver for p6 (env P6_NOA passed through) (stage 2). One p5 process per class, BelowNormal, output per class to
{tag}_out/c{i}.txt (written fresh), done-record line appended to {tag}_done.txt only after the class finished.
usage: python drive5.py R classfile tag ALLOW29 MAXMULT nworkers [order=asc|file:list]"""
import subprocess, sys, os, threading, time
ENV = dict(os.environ, P6_NOA=os.environ.get('P6_NOA', '0'))
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import _prio; _prio.below_normal()
R, cf, tag, a29, mm, nw = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], int(sys.argv[6])
N = sum(1 for l in open(cf) if l.strip() and not l.startswith('#'))
os.makedirs(tag + '_out', exist_ok=True)
done = set()
if os.path.exists(tag + '_done.txt'):
    for l in open(tag + '_done.txt'):
        if l.startswith('cls'): done.add(int(l.split()[1]))
order = list(range(N))
if len(sys.argv) > 7 and sys.argv[7].startswith('file:'):
    order = [int(x) for x in open(sys.argv[7][5:]).read().split()]
todo = [i for i in order if i not in done]
lock = threading.Lock(); t0 = time.time()
print(f'{len(done)} done, {len(todo)} to do', flush=True)
def run(i):
    out = f'{tag}_out/c{i}.txt'
    if os.path.exists(out): os.remove(out)
    t = time.time()
    p = subprocess.run([os.environ.get('P6_EXE', './p6run.exe'), R, cf, str(i), str(i + 1), out, a29, mm], capture_output=True, text=True,
                       creationflags=0x4000, env=ENV)
    lines = [l for l in p.stdout.splitlines() if l.startswith('cls')]
    if p.returncode != 0 or len(lines) != 1:
        with lock: print(f'class {i} FAILED rc={p.returncode} {p.stderr[:200]}', flush=True)
        return
    with lock:
        with open(tag + '_done.txt', 'a') as f: f.write(lines[0] + f' sec {time.time()-t:.1f}\n')
        done.add(i)
        if len(done) % 25 == 0: print(f'{len(done)}/{N} done, {time.time()-t0:.0f}s', flush=True)
with ThreadPoolExecutor(nw) as ex: list(ex.map(run, todo))
print('ALL DONE' if len(done) == N else f'{len(done)}/{N}', flush=True)
