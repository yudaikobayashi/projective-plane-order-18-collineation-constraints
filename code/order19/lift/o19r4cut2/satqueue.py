"""SAT 2nd implementation for r_K = 5 classes whose C second pass is complete: extra rows = the rows that killed in
r5/pass2_c{i}.jsonl, 2 shards, classes in sequence.  usage: python -I satqueue.py idx,idx,..."""
import sys, os, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
P = json.load(open(os.path.join(HERE, 'r5', 'plan.json')))
env = dict(os.environ, RUNSDIR='r5/runs', CFEXE='cf2.exe')
for i in [int(x) for x in sys.argv[1].split(',')]:
    p = P[i]; cheap = ','.join(map(str, p['rows'][:2])); rows = []
    for l in open(os.path.join(HERE, 'r5', f'pass2_c{i}.jsonl')):
        d = json.loads(l)
        if d['dead']:
            for r in d['tries'][-1][0].replace('n:', '').split(','):
                if int(r) not in rows: rows.append(int(r))
    procs = [subprocess.Popen([sys.executable, '-I', os.path.join(HERE, 'survsat.py'), f'r5:{i}', str(p['A']), str(p['B']), cheap, ','.join(map(str, rows[:4])), f'c{i}',
                               os.path.join(HERE, 'r5', f'survsat_c{i}.jsonl')], env=dict(env, SHARD=f'{k}/2'),
                              stdout=open(os.path.join(HERE, 'logs', f'survsat_c{i}_s{k}.log'), 'a'), stderr=open(os.path.join(HERE, 'logs', f'survsat_c{i}_s{k}.err'), 'a')) for k in range(2)]
    for q in procs: q.wait()
