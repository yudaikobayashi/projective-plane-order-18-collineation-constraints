"""Resumable driver for p3 (r_K=4 column-side clique classification).
Runs p3.exe on blocks of classes, each run <= 590 s (killed externally), BelowNormal, 1 thread.
done: p3_done.txt (one line per finished class: the 'cls ...' line); output K: k4_all.txt
usage: python drive3.py [maxwall_seconds]"""
import subprocess, sys, time, os
BELOW = 0x00004000
N = sum(1 for _ in open('p1_17.txt'))
done = {}
if os.path.exists('p3_done.txt'):
    for l in open('p3_done.txt'):
        if l.startswith('cls'): done[int(l.split()[1])] = l.strip()
maxwall = float(sys.argv[1]) if len(sys.argv) > 1 else 1e9
t0 = time.time(); block = 40
while time.time() - t0 < maxwall:
    todo = [i for i in range(N) if i not in done]
    if not todo: print('ALL DONE'); break
    a = todo[0]; b = a + 1
    while b < N and b - a < block and b not in done: b += 1
    p = subprocess.Popen(['./p3.exe', 'p1_17.txt', str(a), str(b), 'k4_all.txt'], stdout=subprocess.PIPE, text=True, creationflags=BELOW)
    timer_kill = time.time() + 590
    out = []
    try:
        o, _ = p.communicate(timeout=590)
        out = o.splitlines()
    except subprocess.TimeoutExpired:
        p.kill(); o, _ = p.communicate(); out = o.splitlines()
        print(f'block {a}-{b} killed', flush=True)
    newly = 0
    with open('p3_done.txt', 'a') as f:
        for l in out:
            if l.startswith('cls'):
                k = int(l.split()[1])
                if k not in done: done[k] = l; f.write(l + '\n'); newly += 1
    print(f'block {a}-{b}: finished {newly}, total {len(done)}/{N}', flush=True)
    if newly == 0:
        print(f'class {a} did not finish within 590 s -> needs splitting; stop'); break
