"""Resumable parallel driver for av.exe jenum (p = 19, a = 1).
usage: python driver.py W [full]
full: check EVERY subtask (one job per subtask); resume = subtasks that already have a 'check' line in run/done.txt.
subtasks = chunks of CH canonical j-structures; a seeded 5% sample runs in 'check' mode, the rest in 'count' mode.
results: run/done.txt (one line per finished subtask, prefixed by mode), survivors: run/surv_<sub>.txt"""
import os, subprocess, sys, threading, queue, random, math
here = os.path.dirname(os.path.abspath(__file__)); exe = os.path.join(here, 'av.exe'); d = os.path.join(here, 'run')
os.makedirs(d, exist_ok=True)
W = int(sys.argv[1]); FULL = len(sys.argv) > 2 and sys.argv[2] == 'full'; CH = 64; SEED = 20261209; FRAC = 0.05; BELOW = 0x00004000
o = subprocess.run([exe, 'jsubs', '19', str(CH)], capture_output=True, text=True).stdout.split()
N = int(o[o.index('subs') + 1])
samp = sorted(random.Random(SEED).sample(range(N), math.ceil(FRAC * N)))
open(os.path.join(d, 'sample.txt'), 'w').write(f'N {N} CH {CH} SEED {SEED} k {len(samp)}\n' + ' '.join(map(str, samp)) + '\n')
done = set()
p = os.path.join(d, 'done.txt')
if os.path.exists(p):
    for line in open(p):
        w = line.split()
        if len(w) > 3 and w[1] == 'sub' and (not FULL or w[0] == 'check'): done.add(int(w[2]))
S = set(samp); jobs = []
for s in samp:
    if s not in done: jobs.append(('check', s, s + 1))
run = []
if FULL: jobs += [('check', s, s + 1) for s in range(N) if s not in done and s not in S]
for s in (range(N) if not FULL else []):
    if s in S or s in done:
        if run: jobs.append(('count', run[0], run[-1] + 1)); run = []
        continue
    run.append(s)
    if len(run) == 10: jobs.append(('count', run[0], run[-1] + 1)); run = []
if run: jobs.append(('count', run[0], run[-1] + 1))
q = queue.Queue()
for j in jobs: q.put(j)
print(f'FULL {FULL} N {N} sample {len(samp)} done {len(done)} jobs {len(jobs)}', flush=True)
lock = threading.Lock()
def work():
    while True:
        try: mode, s0, s1 = q.get_nowait()
        except queue.Empty: return
        args = [exe, 'jenum', '19', str(CH), str(s0), str(s1), mode]
        if mode == 'check': args.append(os.path.join(d, f'surv_{s0}.txt'))
        pr = subprocess.Popen(args, stdout=subprocess.PIPE, text=True, creationflags=BELOW)
        for line in pr.stdout:
            if line.startswith('sub'):
                with lock:
                    with open(p, 'a') as f: f.write(mode + ' ' + line)
        pr.wait()
        with lock: print(mode, s0, s1, 'rc', pr.returncode, flush=True)
ths = [threading.Thread(target=work) for _ in range(W)]
for t in ths: t.start()
for t in ths: t.join()
print('FINISHED', flush=True)
