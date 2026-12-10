"""Integer Farkas certificate on the symmetry-reduced variables (symlp.py setup), checked in exact integers
against EVERY candidate block (all 46k rows, not only the distinct ones).  usage: symcert.py ci K"""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
src = open("symlp.py").read().split("t0 = time.time()")[0]
sys.argv = ["symlp.py", sys.argv[1], sys.argv[2]]
exec(src)
K = int(sys.argv[2])
cons = [LinearConstraint(A, -np.inf, 0), LinearConstraint(obj.reshape(1, -1), 1, np.inf)]
t0 = time.time()
res = milp(c=np.zeros(NV) + 0.0, constraints=cons, integrality=np.ones(NV), bounds=Bounds(-K, K), options={"time_limit": 600})
print("milp", res.status, res.message, f"{time.time()-t0:.1f}s", flush=True)
if res.x is not None:
    y = [int(round(v)) for v in res.x]
    # exact check over all blocks
    worst = -10**9
    for ids in bids:
        s = sum(y[porb[p]] for p in itertools.combinations(ids, 2)) + sum(y[npo + oorb[x]] for x in ids)
        worst = max(worst, s)
    val = sum(need(*p)*y[porb[p]] for p in P) + 15*sum(y[npo + oorb[x]] for x in range(108))
    print(f"EXACT: max over all {len(bids)} blocks of y(B) = {worst} (must be <= 0); b.y = {val} (must be > 0)")
    pickle.dump(dict(porb=porb, oorb=oorb, y=y, P=P, npo=npo, Q=Q, L=L), open(f"intcert_{ci}.pkl", "wb"))
