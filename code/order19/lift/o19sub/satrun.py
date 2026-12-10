"""Run satsub.py (SAT + column/multiplier symmetry breaking) on a list of sub-configurations, each in a child process with a
hard timeout.  usage: python -I satrun.py OUT TIMEOUT ROWS1 ROWS2 ...  (ROWS = comma-separated digit rows)"""
import sys, os, json, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
out, T = sys.argv[1], float(sys.argv[2])
done = set(json.loads(l)['rows'] for l in open(out)) if os.path.exists(out) else set()
for rows in sys.argv[3:]:
    if rows in done: continue
    t0 = time.time()
    try: r = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'satsub.py'), rows], capture_output=True, text=True, timeout=T).stdout.strip()
    except subprocess.TimeoutExpired: r = 'TIMEOUT'
    open(out, 'a').write(json.dumps(dict(rows=rows, res=r, sec=round(time.time() - t0, 1))) + '\n')
