"""J = 30: the 6 non-pure cells form a 2x3, 3x2 or 3x3-minus-diagonal pattern H (J = 31, 33-35 impossible).
Check that every admissible non-pure filling h of H (cells sum 3, no pure cell, every row/col symbol count in {0,3})
has a Latin filling with the same row/col symbol sets => the pure part always completes to a Latin square L with
L|H a Latin trade region.  (Then generating f from (L, H) is complete.)"""
import itertools
from ortools.sat.python import cp_model
pats = {"2x3": [(r, c) for r in range(2) for c in range(3)],
        "3x3-diag": [(r, c) for r in range(3) for c in range(3) if r != c]}
for name, H in pats.items():
    rows = sorted({r for r, c in H}); cols = sorted({c for r, c in H}); S = range(6)
    m = cp_model.CpModel(); h = {(r, c, s): m.NewIntVar(0, 2, "") for (r, c) in H for s in S}  # <=2: no pure cell
    for (r, c) in H: m.Add(sum(h[r, c, s] for s in S) == 3)
    yr = {(r, s): m.NewBoolVar("") for r in rows for s in S}; yc = {(c, s): m.NewBoolVar("") for c in cols for s in S}
    for r in rows:
        for s in S: m.Add(sum(h[r, c, s] for c in cols if (r, c) in H) == 3 * yr[r, s])
    for c in cols:
        for s in S: m.Add(sum(h[r, c, s] for r in rows if (r, c) in H) == 3 * yc[c, s])
    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(s): super().__init__(); s.n = 0; s.bad = 0
        def on_solution_callback(s):
            s.n += 1
            R = {r: {x for x in S if s.Value(yr[r, x])} for r in rows}; C = {c: {x for x in S if s.Value(yc[c, x])} for c in cols}
            # Latin filling: assign each cell a symbol in R[r] & C[c], distinct per row and col, using each row/col set exactly
            ok = False
            for fill in itertools.product(*[sorted(R[r] & C[c]) for (r, c) in H]):
                F = dict(zip(H, fill))
                if all(sorted(F[r, c] for c in cols if (r, c) in H) == sorted(R[r]) for r in rows) and \
                   all(sorted(F[r, c] for r in rows if (r, c) in H) == sorted(C[c]) for c in cols): ok = True; break
            if not ok: s.bad += 1
    cb = CB(); sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
    sv.Solve(m, cb); print(f"{name}: admissible fillings {cb.n}, without a Latin filling {cb.bad}")
