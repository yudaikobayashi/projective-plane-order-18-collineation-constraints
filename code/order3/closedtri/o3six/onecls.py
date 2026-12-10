"""Does one further block class exist?  = exact cover of the 108 orbits by 6 candidate blocks."""
import sys, pickle, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
res = pickle.load(open("blocks.pkl", "rb")); g = 6
for ci, (Q, B) in enumerate(res):
    O = [(m, i) for m in range(18) for i in range(g)]; oid = {o: k for k, o in enumerate(O)}
    masks = [sum(1 << oid[o] for o in blk) for blk in B]
    by = [[] for _ in range(108)]
    for k, mk in enumerate(masks):
        for a in range(108):
            if mk >> a & 1: by[a].append(k)
    full = (1 << 108) - 1; nsol = [0]; t0 = time.time()
    def rec(cov, depth):
        if cov == full: nsol[0] += 1; return nsol[0] >= 1
        best = None
        for a in range(108):
            if not cov >> a & 1:
                c = [k for k in by[a] if not masks[k] & cov]
                if best is None or len(c) < len(best): best = c
                if not c: return False
        for k in best:
            if rec(cov | masks[k], depth+1): return True
        return False
    rec(0, 0)
    print(f"cover {ci}: one-class exact cover found: {nsol[0] > 0}  {time.time()-t0:.1f}s", flush=True)
