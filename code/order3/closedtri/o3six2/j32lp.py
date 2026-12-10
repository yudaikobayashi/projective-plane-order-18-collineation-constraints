"""LP on J = 32 configurations: usage j32lp.py cfg_index dec_index ..."""
import sys, pickle, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from genlp import candidates, lp
found = pickle.load(open("j32_configs.pkl", "rb"))
args = list(map(int, sys.argv[1:]))
for ci, di in zip(args[::2], args[1::2]):
    li, it, k, T, sols = found[ci]; x = sols[di]
    QL = [list(T[t]) for t, mlt in enumerate(x) for _ in range(mlt)]
    assert len(QL) == 18
    t0 = time.time(); cand = candidates(QL); t1 = time.time()
    A, b, r = lp(QL, cand)
    print(f"cfg {ci} (rep {li}, intercalate {it}, k {k}) dec {di}: candidates {len(cand)} ({t1-t0:.0f}s), LP status {r.status} {r.message} ({time.time()-t1:.0f}s)", flush=True)
