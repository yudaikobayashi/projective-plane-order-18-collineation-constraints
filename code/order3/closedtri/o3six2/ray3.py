"""Sparse Farkas certificate: min sum(u+v), y = u - v, A^T y <= 0, b.y >= 1 (L1 dual, HiGHS simplex); then y*D rounded for
D = 1..2520, exact int64 check.   usage: ray3.py cfgfile ci di"""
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
Z = sp.vstack([sp.hstack([At, -At]), sp.hstack([sp.csr_matrix(b.reshape(1, -1)), sp.csr_matrix(-b.reshape(1, -1))])]).tocsr()
h = highspy.Highs(); h.setOptionValue("output_flag", False)
lp = highspy.HighsLp(); lp.num_col_ = 2 * nv; lp.num_row_ = Z.shape[0]
lp.col_cost_ = np.ones(2 * nv); lp.col_lower_ = np.zeros(2 * nv); lp.col_upper_ = np.full(2 * nv, highspy.kHighsInf)
lp.row_lower_ = np.concatenate([np.full(At.shape[0], -highspy.kHighsInf), [1.0]]); lp.row_upper_ = np.concatenate([np.zeros(At.shape[0]), [highspy.kHighsInf]])
lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise; lp.a_matrix_.start_ = Z.indptr; lp.a_matrix_.index_ = Z.indices; lp.a_matrix_.value_ = Z.data
lp.a_matrix_.num_col_ = 2 * nv; lp.a_matrix_.num_row_ = Z.shape[0]
h.passModel(lp); h.run()
uv = np.array(h.getSolution().col_value)
yv = uv[:nv] - uv[nv:]; yv = yv / np.min(np.abs(yv[np.abs(yv) > 1e-9])); opt = float(b @ yv)
msg = f"{tag}: L1 dual {h.modelStatusToString(h.getModelStatus())} opt b.y = {opt:.6f}"
Ai = At.astype(np.int64); bi = np.array(rhs + [n - 3] * len(O), dtype=np.int64); ok = False
for D in range(1, 2521):
    y = np.rint(yv * D).astype(np.int64); lhs = Ai @ y; by = int(bi @ y)
    if lhs.max() <= 0 and by > 0: ok = True; break
if ok:
    msg += f", integer certificate OK (D {D}, max|y| {int(np.abs(y).max())}, b.y {by})"
    pickle.dump(dict(QL=QL, y=[int(v) for v in y]), open(tag + ".pkl", "wb"))
else: msg += ", rounding FAILED"
msg += f" ({time.time()-t0:.0f}s)"; print(msg, flush=True); open(tag + ".ray3.done", "w").write(msg + "\n")
