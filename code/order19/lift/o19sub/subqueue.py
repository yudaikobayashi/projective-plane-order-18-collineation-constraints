"""Sequential queue of 4-row sub-configuration runs.  For each KEYIDX:A:B:ROWS (sub4.json key index; A, B = pair rows; ROWS =
the two other rows): (1) first pass, C star filter over all cubes (q4aqueue.py -> cf_q.exe, W workers, checkpointed);
(2) full 4-row check of every star survivor, SAT (q4full.py, COLSYM) and C (q4h.py: cf_leaf sigma leaves + sub.exe), 1 process each.  Resumable: rerun the same command.
usage: python -I subqueue.py W KEYIDX:A:B:ROWS ...   (tag = s<KEYIDX>)"""
import sys, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
W = sys.argv[1]
env = dict(os.environ, RUNSABS=os.path.join(HERE, 'runs'), COLSYM='1', ABLATE='')
for spec in sys.argv[2:]:
    ki, A, B, rows = spec.split(':')
    done = os.path.join(HERE, 'runs', 'done.txt')
    if not (os.path.exists(done) and any(l.startswith(f's{ki} ') for l in open(done))):
        subprocess.run([sys.executable, '-I', os.path.join(HERE, 'q4aqueue.py'), ki, A, B, rows, W, f's{ki}'])
    lg = lambda n: open(os.path.join(HERE, 'logs', n), 'a')
    p1 = subprocess.Popen([sys.executable, '-I', os.path.join(HERE, 'q4full.py'), f'sub4:{ki}', A, B, rows, f's{ki}', os.path.join(HERE, f'q4_s{ki}.jsonl')], env=env, stdout=lg(f'q4_s{ki}.out'), stderr=lg(f'q4_s{ki}.err'))
    p2 = subprocess.Popen([sys.executable, '-I', os.path.join(HERE, 'q4h.py'), f'sub4:{ki}', A, B, rows, f's{ki}', os.path.join(HERE, f'q4h_s{ki}.jsonl')], env=env, stdout=lg(f'q4h_s{ki}.out'), stderr=lg(f'q4h_s{ki}.err'))
    p1.wait(); p2.wait()
