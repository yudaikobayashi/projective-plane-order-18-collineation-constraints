"""Integer Farkas certificate by MIP (HiGHS): integer y in [-U, U], A^T y <= 0, b.y >= 1.  usage: intcert.py cfgfile ci di [U] [timelimit]"""
import sys, os, pickle, time, itertools
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
import numpy as np, scipy.sparse as sp, highspy
from genlp import build
cfgfile, ci, di = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); U = int(sys.argv[4]) if len(sys.argv) > 4 else 2
tl = float(sys.argv[5]) if len(sys.argv) > 5 else 3000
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
M = sp.vstack([At, sp.csr_matrix(b.reshape(1, -1))]).tocsr()
h = highspy.Highs(); h.setOptionValue("time_limit", tl); h.setOptionValue("threads", 4)
lp = highspy.HighsLp(); lp.num_col_ = nv; lp.num_row_ = M.shape[0]
lp.col_cost_ = -b; lp.col_lower_ = np.full(nv, -U, float); lp.col_upper_ = np.full(nv, U, float)
lp.row_lower_ = np.concatenate([np.full(len(cand), -highspy.kHighsInf), [1.0]]); lp.row_upper_ = np.concatenate([np.zeros(len(cand)), [highspy.kHighsInf]])
lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise; lp.a_matrix_.start_ = M.indptr; lp.a_matrix_.index_ = M.indices; lp.a_matrix_.value_ = M.data
lp.a_matrix_.num_col_ = nv; lp.a_matrix_.num_row_ = M.shape[0]
lp.integrality_ = [highspy.HighsVarType.kInteger] * nv
h.passModel(lp); h.run()
st = h.modelStatusToString(h.getModelStatus()); msg = f"{tag}: MIP U={U} {st}"
sol = h.getSolution().col_value
if len(sol) == nv:
    y = np.array([int(round(v)) for v in sol], dtype=np.int64)
    lhs = At.astype(np.int64) @ y; by = int(np.array(b, dtype=np.int64) @ y)
    if lhs.max() <= 0 and by > 0:
        msg += f", integer certificate OK (max|y| {int(np.abs(y).max())}, b.y {by})"
        pickle.dump(dict(QL=QL, y=[int(v) for v in y]), open(tag + ".pkl", "wb"))
    else: msg += f", solution not a certificate (max A^T y {lhs.max()}, b.y {by})"
msg += f" ({time.time()-t0:.0f}s)"; print(msg, flush=True); open(tag + ".mip.done", "w").write(msg + "\n")
