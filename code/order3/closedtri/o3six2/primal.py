import sys, pickle, os, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from genlp import lp
cfg, ci, di = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); tag = f"runsC/{os.path.splitext(cfg)[0]}_{ci}_{di}"
rec = pickle.load(open(cfg, "rb"))[ci]; T, sols = rec[-2], rec[-1]
QL = [list(T[t]) for t, mlt in enumerate(sols[di]) for _ in range(mlt)]
cand = pickle.load(open(tag + "_cand.pkl", "rb")); t0 = time.time()
A, b, r = lp(QL, cand); print(f"{tag}: candidates {len(cand)}, primal LP status {r.status} {r.message[:40]} ({time.time()-t0:.0f}s)", flush=True)
