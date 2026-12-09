"""Resumable driver for the a = 1 search (see NOTES.md; launched 2026-12-08 as run_a1).
usage: python driver.py W [tag]
  tasks = (T representative ti, first-i-pair branch sub) from `arc19r.exe subs 19` (455 subtasks).
  Each subtask: SUB=sub arc19r.exe enum2 19 ti ti+1 run_<tag>/surv_<ti>_<sub>.txt, BelowNormal priority.
  Finished subtasks are appended to run_<tag>/done.txt (the task line); a restart skips them.
  Survivors (expected: none) must then go through the complete test:
      ../../agents/o19arc/s2f.cpp  (s2f 19 file)   -- reconstructs exterior lines, checks the plane axioms.
Check after the run: every subtask line present exactly once, no 'INCOMPLETE', sum of 'canon' ~ 1.0e8
(Knuth estimate), all surv_* files empty (or survivors handed to s2f)."""
import os, subprocess, sys, threading, queue
here = os.path.dirname(os.path.abspath(__file__))
W = min(14, int(sys.argv[1])); tag = sys.argv[2] if len(sys.argv) > 2 else 'a1'
exe = os.path.join(here, 'arc19r.exe')
d = os.path.join(here, 'run_' + tag); os.makedirs(d, exist_ok=True)
donef = os.path.join(d, 'done.txt')
done = set()
if os.path.exists(donef):
    for line in open(donef):
        w = line.split()
        if len(w) > 3 and w[0] == 'task' and 'INCOMPLETE' not in line:
            done.add((int(w[1]), int(w[3])))
subs = []
for line in subprocess.run([exe, 'subs', '19'], capture_output=True, text=True).stdout.splitlines():
    w = line.split()
    if w and w[0] == 'T':
        subs.append(int(w[3]))
q = queue.Queue()
for ti, ns in enumerate(subs):
    for s in range(ns):
        if (ti, s) not in done:
            q.put((ti, s))
print(f'{q.qsize()} subtasks to run, {len(done)} done', flush=True)
lock = threading.Lock()
BELOW = 0x00004000 if os.name == 'nt' else 0
def work():
    while True:
        try:
            ti, s = q.get_nowait()
        except queue.Empty:
            return
        out = os.path.join(d, f'surv_{ti}_{s}.txt')
        if os.path.exists(out):
            os.remove(out)
        env = dict(os.environ); env['SUB'] = str(s)
        r = subprocess.run([exe, 'enum2', '19', str(ti), str(ti + 1), out], capture_output=True, text=True,
                           env=env, creationflags=BELOW)
        lines = [l for l in r.stdout.splitlines() if l.startswith('task')]
        with lock:
            with open(donef, 'a') as f:
                for l in lines:
                    f.write(l + '\n')
ths = [threading.Thread(target=work) for _ in range(W)]
for t in ths: t.start()
for t in ths: t.join()
# results file: summary over done.txt (re-written on every finish, so a resumed run refreshes it)
tot = {}; canon = 0; leaves = 0; s1 = 0; s2 = 0; inc = 0
for line in open(donef):
    w = line.split()
    if len(w) > 3 and w[0] == 'task':
        if 'INCOMPLETE' in line: inc += 1; continue
        tot[(int(w[1]), int(w[3]))] = tot.get((int(w[1]), int(w[3])), 0) + 1
        k = {w[i]: w[i + 1] for i in range(6, len(w) - 1, 2)}
        canon += int(k['canon']); leaves += int(k['leaves']); s1 += int(k['stage1']); s2 += int(k['stage2'])
need = sum(subs)
dup = sum(1 for v in tot.values() if v > 1)
surv = [f for f in os.listdir(d) if f.startswith('surv_') and os.path.getsize(os.path.join(d, f)) > 0]
with open(os.path.join(d, 'results.txt'), 'w') as f:
    f.write(f'subtasks done {len(tot)} / {need}  duplicates {dup}  incomplete-lines {inc}\n')
    f.write(f'leaves {leaves}  canon {canon}  stage1pass {s1}  stage2pass {s2}\n')
    f.write(f'nonempty survivor files {len(surv)}: {" ".join(sorted(surv))}\n')
    f.write('COMPLETE\n' if len(tot) == need and not surv and s2 == 0 else 'NOT COMPLETE or survivors present\n')
print('driver finished', flush=True)
