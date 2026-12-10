"""J = 32: per decomposition orbit rep: candidates (genlp), LP, and if infeasible an exact integer Farkas certificate
y (pairs + orbits) with A^T y <= 0 and b.y > 0, found from the dual LP and rationalised, verified in exact integers.
usage: j32cert.py cfg dec   -> runsC/j32_<cfg>_<dec>.done / .pkl"""
import sys, os, pickle, time, itertools
from fractions import Fraction
from math import lcm
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import numpy as np
from scipy.optimize import linprog
from genlp import candidates, lp, build
os.makedirs("runsC", exist_ok=True)
cfgfile = sys.argv[3] if len(sys.argv) > 3 else "j32_configs.pkl"
ci, di = int(sys.argv[1]), int(sys.argv[2]); tag = f"runsC/{os.path.splitext(cfgfile)[0]}_{ci}_{di}"
if os.path.exists(tag + ".done"): sys.exit()
found = pickle.load(open(cfgfile, "rb")); rec = found[ci]; T, sols = rec[-2], rec[-1]
QL = [list(T[t]) for t, mlt in enumerate(sols[di]) for _ in range(mlt)]
t0 = time.time()
if os.path.exists(tag + "_cand.pkl"): cand = pickle.load(open(tag + "_cand.pkl", "rb"))
else: cand = candidates(QL); pickle.dump(cand, open(tag + "_cand.pkl", "wb"))
A, b, r = lp(QL, cand)
msg = f"{tag}: candidates {len(cand)}, LP status {r.status}"
if r.status != 0:   # infeasible or numerical trouble: look for a Farkas certificate directly
    At = A.T.tocsr(); m = A.shape[0]
    # dual: max b.y  s.t. A^T y <= 0, -1 <= y <= 1
    d = linprog(-b, A_ub=At, b_ub=np.zeros(At.shape[0]), bounds=(-1, 1), method="highs")
    ok = False
    for den in (1, 2, 3, 4, 6, 8, 12, 24, 60, 120, 840, 5040, 10**6):
        fr = [Fraction(v).limit_denominator(den) for v in d.x]
        L = lcm(*[f.denominator for f in fr]); y = [int(f * L) for f in fr]
        yv = np.array(y, dtype=np.int64)
        lhs = A.T.astype(np.int64) @ yv          # exact: integer matrix x integer vector
        by = int(np.dot(np.array(b, dtype=np.int64), yv))
        if lhs.max() <= 0 and by > 0: ok = True; break
    msg += f", dual opt {-d.fun:.4f}, integer certificate {'OK' if ok else 'FAILED'}"
    if ok:
        msg += f" (den {den}, max|y| {max(map(abs, y))}, b.y {by}, max A^T y {lhs.max()})"
        pickle.dump(dict(QL=QL, y=y), open(tag + ".pkl", "wb"))
msg += f" ({time.time()-t0:.0f}s)"
print(msg, flush=True); open(tag + ".done", "w").write(msg + "\n")
