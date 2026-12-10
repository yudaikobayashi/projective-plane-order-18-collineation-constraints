"""control: same CNF as isplit (ord+pair), solved monolithically by pysat cadical195 (no assumptions)."""
import sys, os, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from run import *
import _prio
from pysat.solvers import Solver
_prio.below_normal()
i, k = map(int, sys.argv[1].split(':'))
K = read_Ks(KF)[0]; LA = skeletons(K[RA], p, True); LB = skeletons(K[RB], p, False)
F, P = make(K, LA, LB, i, k, {'ord', 'pair'})
t0 = time.time(); s = Solver(name=sys.argv[2] if len(sys.argv) > 2 else 'cadical195', bootstrap_with=F.cl); r = s.solve()
print(json.dumps(dict(i=i, k=k, mono=True, solver=sys.argv[2] if len(sys.argv) > 2 else 'cadical195', res=r, sec=round(time.time() - t0, 1))), flush=True)
