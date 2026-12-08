# independent stage-4 check for the alive B of a class (alive_<k>.json, uniq_<k>.npy), both sides.
# usage: python run_alive.py k [maxsec]   -> v_<k>.jsonl (one line per index, resumable; stops after maxsec)
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'; os.environ['OMP_NUM_THREADS'] = '1'; os.environ['MKL_NUM_THREADS'] = '1'
import sys, json, time, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, ".."); import _prio; _prio.below_normal()
import vlib
SRC = {41: 'c15heavy', 44: 'c15heavy', 79: 'c15heavy', 51: 'c15heavy', 75: 'c15heavy'}
k = int(sys.argv[1]); maxsec = float(sys.argv[2]) if len(sys.argv) > 2 else 570
d = '../' + SRC[k] + '/'
U = np.load(d + f'uniq_{k}.npy', mmap_mode='r'); al = json.load(open(d + f'alive_{k}.json'))
fn = f'v_{k}.jsonl'
done = set()
if os.path.exists(fn):
    for l in open(fn):
        try: done.add(json.loads(l)['i'])
        except Exception: pass
t0 = time.time()
with open(fn, 'a') as f:
    for i in al:
        if i in done: continue
        if time.time() - t0 > maxsec: print(k, 'paused', len(done), flush=True); sys.exit(3)
        B = np.array(U[i]); r = {'i': i}
        for s in 'td':
            A = vlib.A_of(B, s); adj, det = vlib.adj_det(A)
            if det != 0:
                x = vlib.crit_regular(A); x.pop('clique')
            else:
                x = vlib.crit_singular(A)
            r[s] = x
        f.write(json.dumps(r) + '\n'); f.flush(); done.add(i)
print(k, 'done', len(done), flush=True)
