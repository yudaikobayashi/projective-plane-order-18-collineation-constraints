"""Integer Farkas certificate from HiGHS's dual ray (highspy) on cached candidates.
Primal: A x = b, x >= 0 (A: pairs+orbits x candidates).  Ray y with A^T y <= 0, b.y > 0 (sign fixed after).
Rationalise, scale to integers, verify exactly (int64).   usage: ray.py tag   (tag = runsC/<cfgfile>_<ci>_<di>, cfgfile given as 2nd arg)"""
import sys, os, pickle, time
from fractions import Fraction
from math import lcm
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import numpy as np, highspy
from genlp import lp
cfgfile, ci, di = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
tag = f"runsC/{os.path.splitext(cfgfile)[0]}_{ci}_{di}"
if os.path.exists(tag + ".ray.done"): sys.exit()
rec = pickle.load(open(cfgfile, "rb"))[ci]; T, sols = rec[-2], rec[-1]
QL = [list(T[t]) for t, mlt in enumerate(sols[di]) for _ in range(mlt)]
cand = pickle.load(open(tag + "_cand.pkl", "rb")) if os.path.exists(tag + "_cand.pkl") else None
if cand is None:
    from genlp import candidates; cand = candidates(QL); pickle.dump(cand, open(tag + "_cand.pkl", "wb"))
t0 = time.time()
from scipy.optimize import linprog
import scipy.sparse as sp
import itertools
from genlp import build
O, oid, pairs, rhs = build(QL); n = len(QL)
rows, cols = [], []
for k, B in enumerate(cand):
    ids = [oid[(m, r)] for m, r in enumerate(B)]
    for a, c in itertools.combinations(ids, 2): rows.append(pairs[(a, c)]); cols.append(k)
    for a in ids: rows.append(len(rhs) + a); cols.append(k)
A = sp.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(rhs) + len(O), len(cand)))
b = np.array(rhs + [n - 3] * len(O), float)
h = highspy.Highs(); h.setOptionValue("output_flag", False)
lpm = highspy.HighsLp(); lpm.num_col_ = A.shape[1]; lpm.num_row_ = A.shape[0]
lpm.col_cost_ = np.zeros(A.shape[1]); lpm.col_lower_ = np.zeros(A.shape[1]); lpm.col_upper_ = np.full(A.shape[1], highspy.kHighsInf)
lpm.row_lower_ = b; lpm.row_upper_ = b
lpm.a_matrix_.format_ = highspy.MatrixFormat.kColwise; lpm.a_matrix_.start_ = A.indptr; lpm.a_matrix_.index_ = A.indices; lpm.a_matrix_.value_ = A.data
lpm.a_matrix_.num_col_ = A.shape[1]; lpm.a_matrix_.num_row_ = A.shape[0]
h.passModel(lpm); h.setOptionValue("presolve", "off"); h.run()
st = h.modelStatusToString(h.getModelStatus()); msg = f"{tag}: candidates {len(cand)}, HiGHS {st}"
_, ex, ray = h.getDualRay()
ok = False
if ex:
    yr = np.array(ray)
    Ai = A.astype(np.int64); Ati = Ai.T.tocsr(); bi = np.array(rhs + [n - 3] * len(O), dtype=np.int64)
    for sgn in (1, -1):
        for den in (1, 2, 3, 4, 6, 12, 60, 840, 10**4, 10**6, 10**8):
            sc = np.max(np.abs(yr)); fr = [Fraction(float(sgn * v / sc)).limit_denominator(den) for v in yr]
            L = lcm(*[f.denominator for f in fr]); y = np.array([int(f * L) for f in fr], dtype=object)
            if max(abs(int(v)) for v in y) > 10**12: continue
            y64 = y.astype(np.int64); lhs = Ati @ y64; by = int(bi @ y64)
            if lhs.max() <= 0 and by > 0: ok = True; break
        if ok: break
    if ok:
        msg += f", integer certificate OK (den {den}, max|y| {int(np.abs(y64).max())}, b.y {by})"
        pickle.dump(dict(QL=QL, y=[int(v) for v in y64]), open(tag + ".pkl", "wb"))
    else: msg += ", ray found but rounding FAILED"
else: msg += ", no dual ray"
msg += f" ({time.time()-t0:.0f}s)"; print(msg, flush=True); open(tag + ".ray.done", "w").write(msg + "\n")
