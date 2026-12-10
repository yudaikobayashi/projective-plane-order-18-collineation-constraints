"""Positive control on the real twin PG(2,16)/C17 (p = 17): rows A, B fixed from the true lift, two more rows free.
sub17.exe (C) must answer SAT (verified), and the SAT model (subcnf, p = 17) too.  Also: drop the fixing -> still SAT."""
import sys, os, json, subprocess, itertools, random, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..')); import _prio; _prio.below_normal()
R = os.path.join(HERE, '..', '..')
K = [list(map(int, r)) for r in open(os.path.join(R, 'agents/o19lift/pgK_16.txt')).read().split()[0].split(';')]
S = json.load(open(os.path.join(R, 'agents/o19lift/pgS_16.txt')))
import subcnf; subcnf.p = 17; subcnf.X = range(1, 17)
from pysat.solvers import Solver
NF = int(sys.argv[3]) if len(sys.argv) > 3 else 2
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 5):
    rows = random.sample(range(15), 4)
    fx = ';'.join(f'{i}:{j}:' + ','.join(map(str, S[a][j])) for i, a in enumerate(rows[:NF]) for j in range(15) if S[a][j])
    t0 = time.time()
    rc = subprocess.run([os.path.join(HERE, 'sub17.exe'), ','.join(''.join(map(str, K[a])) for a in rows), 'fix=' + fx, 'nodelim=200000000'], capture_output=True, text=True).stdout.strip()
    tc = time.time() - t0
    Kr = [K[a] for a in rows]; cl, V, _ = subcnf.cnf_full(Kr, [0, 1, 2, 3])
    s = Solver(name='cadical195', bootstrap_with=cl); t0 = time.time()
    r = s.solve(assumptions=[V(x, i, j) for i, a in enumerate(rows[:NF]) for j in range(15) for x in S[a][j]])
    # negative twist: swap one label between two cells of row A (keeps sizes) -> R1/R2 almost surely broken
    a = rows[0]; js = [j for j in range(15) if S[a][j]]; T = [list(S[a][j]) for j in range(15)]
    T[js[0]][0], T[js[1]][0] = T[js[1]][0], T[js[0]][0]
    fx2 = ';'.join([f'0:{j}:' + ','.join(map(str, T[j])) for j in range(15) if T[j]] + [f'1:{j}:' + ','.join(map(str, S[rows[1]][j])) for j in range(15) if S[rows[1]][j]])
    rc2 = subprocess.run([os.path.join(HERE, 'sub17.exe'), ','.join(''.join(map(str, K[a])) for a in rows), 'fix=' + fx2, 'nodelim=200000000'], capture_output=True, text=True).stdout.strip()
    print(json.dumps(dict(rows=rows, C=rc, Csec=round(tc, 1), SAT=r, SATsec=round(time.time() - t0, 1), C_twisted=rc2)), flush=True)
