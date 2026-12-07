# H(W) for W=52 (coarse.py setting): find a nonnegative integral solution with B_t >= span counts
# (MILP), then check it exactly. Shows that the linear + nonnegativity argument stops at 56.
from coarse import *
import sys, numpy as np
from math import lcm
from scipy.optimize import milp, LinearConstraint, Bounds
W = int(sys.argv[1]) if len(sys.argv) > 1 else 52
fixed = {}
for t in types:
    m = min(w(t), N - w(t))
    if m == 0: fixed[t] = 1
    elif m < 20: fixed[t] = 0
    elif m <= W: fixed[t] = low[t]
unk, free, expr = solve_param(types, (nf, 1, no), half, fixed, rep)
nfr = len(free); nz = len(unk)
rows = []; lo = []; hi = []
for j, u in enumerate(unk):
    if j in free: continue
    c0, co = expr[j]
    d = lcm(*([int(c0.q)] + [int(x.q) for x in co]))
    r = [0.0] * (nfr + nz)
    for k in range(nfr): r[k] = -float(co[k] * d)
    r[nfr + j] = float(d)
    rows.append(r); val = float(c0 * d); lo.append(val); hi.append(val)
lb = [float(low[unk[f]]) for f in free] + [float(low[u]) for u in unk]
res = milp(np.zeros(nfr + nz), constraints=LinearConstraint(np.array(rows), lo, hi),
           integrality=np.ones(nfr + nz), bounds=Bounds(lb, np.inf), options={'time_limit': 300})
print(f"W={W}: {nz} unknown types, {nfr} free;", res.message)
if res.status == 0:
    y = [Q(int(round(v))) for v in res.x[:nfr]]
    ok = True
    for j, u in enumerate(unk):
        c0, co = expr[j]; v = c0 + sum((co[k] * y[k] for k in range(nfr)), Q(0))
        if v.q != 1 or v < low[u]: ok = False
    print("exact check (all counts integral and >= span counts):", ok)
    print({unk[f]: int(y[k]) for k, f in enumerate(free)})
