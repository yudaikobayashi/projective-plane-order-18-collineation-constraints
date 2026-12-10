"""Farkas certificate via the bounded dual LP (HiGHS simplex): max b.y, A^T y <= 0, -1 <= y <= 1; then y*D rounded to integers
for D = 1..240, exact int64 check.   usage: ray2.py cfgfile ci di"""
import sys, os, pickle, time, itertools
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import numpy as np, scipy.sparse as sp, highspy
from genlp import build
cfgfile, ci, di = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
tag = f"runsC/{os.path.splitext(cfgfile)[0]}_{ci}_{di}"
rec = pickle.load(open(cfgfile, "rb"))[ci]; T, sols = rec[-2], rec[-1]
QL = [list(T[t]) for t, mlt in enumerate(sols[di]) for _ in range(mlt)]
cand = pickle.load(open(tag + "_cand.pkl", "rb"))
O, oid, pairs, rhs = build(QL); n = len(QL); t0 = time.time()
rows, cols = [], []
for k, B in enumerate(cand):
    ids = [oid[(m, r)] for m, r in enumerate(B)]
    for a, c in itertools.combinations(ids, 2): rows.append(k); cols.append(pairs[(a, c)])
    for a in ids: rows.append(k); cols.append(len(rhs) + a)
nv = len(rhs) + len(O); b = np.array(rhs + [n - 3] * len(O), float)
At = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(cand), nv))
h = highspy.Highs(); h.setOptionValue("output_flag", False)
lp = highspy.HighsLp(); lp.num_col_ = nv; lp.num_row_ = At.shape[0]
lp.col_cost_ = -b; lp.col_lower_ = np.full(nv, -1.0); lp.col_upper_ = np.full(nv, 1.0)
lp.row_lower_ = np.full(At.shape[0], -highspy.kHighsInf); lp.row_upper_ = np.zeros(At.shape[0])
lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise; lp.a_matrix_.start_ = At.indptr; lp.a_matrix_.index_ = At.indices; lp.a_matrix_.value_ = At.data
lp.a_matrix_.num_col_ = nv; lp.a_matrix_.num_row_ = At.shape[0]
h.passModel(lp); h.run()
yv = np.array(h.getSolution().col_value); opt = float(b @ yv)
msg = f"{tag}: dual LP {h.modelStatusToString(h.getModelStatus())} opt b.y = {opt:.6f}"
Ai = At.astype(np.int64); bi = np.array(rhs + [n - 3] * len(O), dtype=np.int64); ok = False
for D in range(1, 241):
    y = np.rint(yv * D).astype(np.int64); lhs = Ai @ y; by = int(bi @ y)
    if lhs.max() <= 0 and by > 0: ok = True; break
if ok:
    msg += f", integer certificate OK (D {D}, max|y| {int(np.abs(y).max())}, b.y {by})"
    pickle.dump(dict(QL=QL, y=[int(v) for v in y]), open(tag + ".pkl", "wb"))
else: msg += ", rounding FAILED"
msg += f" ({time.time()-t0:.0f}s)"; print(msg, flush=True); open(tag + ".ray2.done", "w").write(msg + "\n")
