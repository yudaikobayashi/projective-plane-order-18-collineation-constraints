# apply the A^{-1} clique criterion (../../criterion/impl2/bv.py) to every surviving structural orbit, both sides.
# positive control first. Results appended to crit_<name>.jsonl (resumable).
import prio, sys, os, json, io, contextlib
import numpy as np
sys.setrecursionlimit(10000)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'criterion', 'impl2'))
from bv import run
from grp import group, buildB

name = sys.argv[1]
I = np.eye(27, dtype=np.int64); J = np.ones((27, 27), dtype=np.int64)
if name == 'ctrl':
    # own control: random F with (F1), A = Y Y^T; the 13 columns must come back as a 13-clique (F4 off)
    for seed in (101, 202):
        rng = np.random.default_rng(seed)
        F = np.array([rng.permutation([0] * 9 + [1] * 9 + [2] * 9) for _ in range(13)]).T
        Y = np.zeros((27, 39), dtype=int)
        for e in range(27):
            for L in range(13): Y[e, 3 * L + F[e, L]] = 1
        r, c, P, mc0 = run('ctrl%d' % seed, (Y @ Y.T).tolist(), f4=False)
        truth = set(tuple(sorted(sum(1 << e for e in range(27) if F[e, L] == s) for s in range(3))) for L in range(13))
        print('  clique == columns of F:', set(tuple(sorted(P[i])) for i in mc0) == truth, flush=True)
    sys.exit()
add, neg, auts, chars = group(name)
S = json.load(open('surv_%s.json' % name))
fn = 'crit_%s.jsonl' % name
done = set()
if os.path.exists(fn):
    for l in open(fn): d = json.loads(l); done.add((d['idx'], d['side']))
for idx, s in enumerate(S):
    B = buildB([np.array(w) for w in s['words']], add, neg)
    for side, G in (('t', B.T @ B), ('d', B @ B.T)):
        if (idx, side) in done: continue
        A = 18 * I + 5 * J - G
        with contextlib.redirect_stdout(io.StringIO()):
            r, c, P, mc0 = run('%s_%d_%s' % (name, idx, side), A.tolist())
        r.update(idx=idx, side=side, rank=[s['r_t'], s['r_d']])
        with open(fn, 'a') as f: f.write(json.dumps(r) + '\n')
        print(idx, side, r['cands'], r['parts'], r['edges'], r['maxclique'], r['nx_maxclique'], r['sec'], flush=True)
