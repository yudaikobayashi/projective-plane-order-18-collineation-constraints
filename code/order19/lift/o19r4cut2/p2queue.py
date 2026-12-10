"""sequential second passes for r_K = 5 classes (waits until the first pass of each class is in r5/queue_done.txt):
(1) pass2.py (C): alts = the next 3 plan rows in progressive mode ('n:'), then rows one by one in cheap mode;
(2) survsat.py (SAT, 2nd implementation, SH-only classes): extra rows = the rows that killed in (1), 2 shards.
usage: python -I p2queue.py W idx,idx,..."""
import sys, os, json, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
W = sys.argv[1]; idxs = [int(x) for x in sys.argv[2].split(',')]
P = json.load(open(os.path.join(HERE, 'r5', 'plan.json')))
env = dict(os.environ, RUNSDIR='r5/runs', CFEXE='cf2.exe')
for i in idxs:
    while not os.path.exists(os.path.join(HERE, 'r5', 'queue_done.txt')) or not any(l.split()[0] == str(i) for l in open(os.path.join(HERE, 'r5', 'queue_done.txt'))): time.sleep(60)
    p = P[i]; cheap = ','.join(map(str, p['rows'][:2])); nxt = p['rows'][2:]
    alts = ['n:' + ','.join(map(str, nxt[:3]))] + [str(r) for r in nxt[:4]]
    out = os.path.join(HERE, 'r5', f'pass2_c{i}.jsonl')
    subprocess.run([sys.executable, '-I', os.path.join(HERE, 'pass2.py'), f'r5:{i}', str(p['A']), str(p['B']), cheap, ';'.join(alts), f'c{i}', out, W], env=env,
                   stdout=open(os.path.join(HERE, 'logs', f'pass2_c{i}.log'), 'a'), stderr=open(os.path.join(HERE, 'logs', f'pass2_c{i}.err'), 'a'))
    if p['sh'] != 10 or not os.path.exists(out): continue
    rows = []
    for l in open(out):
        d = json.loads(l)
        if d['dead']:
            for r in d['tries'][-1][0].replace('n:', '').split(','):
                if int(r) not in rows: rows.append(int(r))
    procs = [subprocess.Popen([sys.executable, '-I', os.path.join(HERE, 'survsat.py'), f'r5:{i}', str(p['A']), str(p['B']), cheap, ','.join(map(str, rows[:4])), f'c{i}',
                               os.path.join(HERE, 'r5', f'survsat_c{i}.jsonl')], env=dict(env, SHARD=f'{k}/2'),
                              stdout=open(os.path.join(HERE, 'logs', f'survsat_c{i}_s{k}.log'), 'a'), stderr=open(os.path.join(HERE, 'logs', f'survsat_c{i}_s{k}.err'), 'a')) for k in range(2)]
    for q in procs: q.wait()
