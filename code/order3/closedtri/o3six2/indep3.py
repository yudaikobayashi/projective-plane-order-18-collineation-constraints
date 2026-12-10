"""Second implementation for the E-closed kill (o3six): for each cover's integer certificate runs/cert_XX.pkl,
enumerate ALL blocks with genlp.candidates (own recursion over Q-lines, not the 3-plex x matching of o3six/blocks.py),
check y(B) <= 0 for every block in exact integers, and recompute b.y > 0.  done-records in runs3/.  usage: indep3.py [ci ...]"""
import sys, os, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from genlp import candidates, entries, base
D6 = r"C:/Users/yudai/Documents/plane11-work/code18/theory/o3six"
L = pickle.load(open(D6 + "/reps.pkl", "rb"))[0]; g = 6
os.makedirs("runs3", exist_ok=True)
cis = [int(a) for a in sys.argv[1:]] or range(64)
for ci in cis:
    done = f"runs3/indep3_{ci:02d}.done"
    if os.path.exists(done): continue
    t0 = time.time()
    d = pickle.load(open(f"{D6}/runs/cert_{ci:02d}.pkl", "rb")); Q, y, porb, oorb, npo = d["Q"], d["y"], d["porb"], d["oorb"], d["npo"]
    assert all(isinstance(v, int) for v in y)
    QL = [[(Q[m][r], L[r][Q[m][r]]) for r in range(g)] for m in range(18)]
    E = entries(QL)
    w = lambda a, b: y[porb[(min(a, b), max(a, b))]]
    ov = [y[npo + oorb[a]] for a in range(108)]
    cand = candidates(QL); mx = None
    for B in cand:
        ids = [m*g + r for m, r in enumerate(B)]
        v = sum(ov[a] for a in ids) + sum(w(a, b) for a, b in itertools.combinations(ids, 2))
        mx = v if mx is None else max(mx, v)
    tot = 15 * sum(ov)
    for a in range(108):
        for b in range(a+1, 108):
            if a // g == b // g: continue
            bs = base(E[a//g][a % g], E[b//g][b % g])
            if bs < 3: tot += (3 - bs) * w(a, b)
    ok = mx <= 0 and tot > 0
    line = f"cover {ci:02d}: blocks {len(cand)}, max y(B) = {mx}, b.y = {tot} => {'VERIFIED' if ok else 'FAILED'} ({time.time()-t0:.0f}s)"
    open(done, "w").write(line + "\n"); print(line, flush=True)
if not sys.argv[1:]: open("runs3/ALLDONE", "w").write("ok\n")
