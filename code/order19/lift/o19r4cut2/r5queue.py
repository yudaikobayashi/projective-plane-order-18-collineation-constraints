"""queue of r_K = 5 first passes: for each class idx in order, W cf2.exe workers in 'cubes' mode (resumable),
first-pass rows = first NR rows of the plan order.  BelowNormal (children inherit).  usage: python -I r5queue.py W NR idx,idx,..."""
import sys, os, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
W, NR = int(sys.argv[1]), int(sys.argv[2]); idxs = [int(x) for x in sys.argv[3].split(',')]
P = json.load(open(os.path.join(HERE, 'r5', 'plan.json')))
for i in idxs:
    p = P[i]; rows = ','.join(map(str, p['rows'][:NR]))
    procs = [subprocess.Popen([os.path.join(HERE, 'cf2.exe'), p['K'], str(p['A']), str(p['B']), 'cubes', os.path.join(HERE, 'r5', 'runs', f'c{i}_w{w}.txt'), str(W), str(w), 'rows=' + rows, 'nodelim=3000000'],
                              stderr=open(os.path.join(HERE, 'logs', f'r5c{i}_w{w}.err'), 'w')) for w in range(W)]
    for q in procs: q.wait()
    with open(os.path.join(HERE, 'r5', 'queue_done.txt'), 'a') as f: f.write(f'{i} rows={rows}\n')
