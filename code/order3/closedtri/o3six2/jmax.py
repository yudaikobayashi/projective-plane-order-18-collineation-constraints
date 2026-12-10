"""Index-3 OA on (row, col, symbol) = (blocks of R1, R2, R3) decomposed into n = 3g transversals (Q-lines), directly:
Q-line m = permutations x[m] (row -> col) and y[m] (row -> symbol); every (r,c), (r,s), (c,s) covered exactly 3 times.
J = #(r,c,s) covered 3 times (pure cells).  Question: is J >= T feasible?   usage: jmax.py g T [timelimit] [eq]
Symmetry breaking: Q-line 0 = identity (columns, symbols relabelled), x-rows of the Q-lines lexicographic is NOT used (multisets)."""
import sys
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
g = int(sys.argv[1]); T = int(sys.argv[2]); tl = float(sys.argv[3]) if len(sys.argv) > 3 else 600; eq = len(sys.argv) > 4
n = 3 * g; R = range(g)
M = cp_model.CpModel()
x = [[[M.NewBoolVar("") for c in R] for r in R] for m in range(n)]
y = [[[M.NewBoolVar("") for s in R] for r in R] for m in range(n)]
z = {}
for m in range(n):
    for r in R:
        M.AddExactlyOne(x[m][r]); M.AddExactlyOne(y[m][r])
    for c in R: M.AddExactlyOne([x[m][r][c] for r in R])
    for s in R: M.AddExactlyOne([y[m][r][s] for r in R])
    for r in R:
        for c in R:
            for s in R:
                v = M.NewBoolVar(""); z[m, r, c, s] = v
                M.AddBoolAnd([x[m][r][c], y[m][r][s]]).OnlyEnforceIf(v)
                M.AddBoolOr([x[m][r][c].Not(), y[m][r][s].Not(), v])
for r in R:
    for c in R: M.Add(sum(x[m][r][c] for m in range(n)) == 3)
    for s in R: M.Add(sum(y[m][r][s] for m in range(n)) == 3)
for c in R:
    for s in R: M.Add(sum(z[m, r, c, s] for m in range(n) for r in R) == 3)
pure = {}
for r in R:
    for c in R:
        for s in R:
            p = M.NewBoolVar(""); pure[r, c, s] = p
            M.Add(sum(z[m, r, c, s] for m in range(n)) == 3).OnlyEnforceIf(p)
            M.Add(sum(z[m, r, c, s] for m in range(n)) <= 2).OnlyEnforceIf(p.Not())
Jv = sum(pure.values())
if eq: M.Add(Jv == T)
else: M.Add(Jv >= T)
for r in R: M.Add(x[0][r][r] == 1); M.Add(y[0][r][r] == 1)
# Q-lines 1..n-1 ordered by the column of row 0 then symbol of row 0 (weak symmetry breaking, valid: Q-lines are a multiset)
key = [sum(c * g * x[m][0][c] for c in R) + sum(s * y[m][0][s] for s in R) for m in range(n)]
for m in range(1, n - 1): M.Add(key[m] <= key[m + 1])
S = cp_model.CpSolver(); S.parameters.max_time_in_seconds = tl; S.parameters.num_workers = 4
st = S.Solve(M)
print(f"g={g} J{'==' if eq else '>='}{T}: {S.StatusName(st)} ({S.WallTime():.0f}s)", flush=True)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    print(" J =", sum(S.Value(p) for p in pure.values()))
