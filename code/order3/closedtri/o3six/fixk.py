"""Fixed cover (orbit structure); k further classes as CP-SAT.  usage: fixk.py coverindex k timelimit workers"""
import sys, pickle, itertools, time
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
res = pickle.load(open("blocks.pkl", "rb"))
ci, k, tl, nw = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
Q = res[ci][0]
O = [(m, i) for m in range(18) for i in range(g)]
cell = [(i, Q[m][i]) for (m, i) in O]
M = cp_model.CpModel()
z = [[[M.NewBoolVar("") for b in range(g)] for o in O] for r in range(k)]
for r in range(k):
    for a in range(108): M.AddExactlyOne(z[r][a])
    for m in range(18):
        for b in range(g): M.AddExactlyOne([z[r][m*g+i][b] for i in range(g)])
    for b in range(g):
        for t in range(3):
            for v in range(g):
                key = lambda a: (cell[a][0], cell[a][1], L[cell[a][0]][cell[a][1]])[t]
                M.Add(sum(z[r][a][b] for a in range(108) if key(a) == v) == 3)
        # same cell -> different blocks
    for a in range(108):
        for a2 in range(a+1, 108):
            if cell[a] == cell[a2]:
                for b in range(g): M.AddBoolOr([z[r][a][b].Not(), z[r][a2][b].Not()])
    for i in range(g): M.Add(z[r][i][i] == 1)
def base(a, a2):
    (i, j), (i2, j2) = cell[a], cell[a2]
    if (i, j) == (i2, j2): return 3
    return (i == i2) + (j == j2) + (L[i][j] == L[i2][j2])
if k >= 2:
    same = {}
    for r in range(k):
        for a in range(108):
            for a2 in range(a+1, 108):
                if O[a][0] == O[a2][0] or base(a, a2) == 3: continue
                s = M.NewBoolVar("")
                ws = []
                for b in range(g):
                    w = M.NewBoolVar(""); M.AddImplication(w, z[r][a][b]); M.AddImplication(w, z[r][a2][b]); ws.append(w)
                    M.AddBoolOr([z[r][a][b].Not(), z[r][a2][b].Not(), w])
                M.Add(s == sum(ws)); same[(r, a, a2)] = s
    for a in range(108):
        for a2 in range(a+1, 108):
            if O[a][0] == O[a2][0] or base(a, a2) == 3: continue
            need = 3 - base(a, a2)
            tot = sum(same[(r, a, a2)] for r in range(k))
            if k == 15: M.Add(tot == need)
            else: M.Add(tot <= need)
    for r in range(k):
        for r2 in range(r+1, k):
            for b in range(g):
                for b2 in range(g):
                    ws = []
                    for a in range(108):
                        w = M.NewBoolVar(""); M.AddImplication(w, z[r][a][b]); M.AddImplication(w, z[r2][a][b2])
                        M.AddBoolOr([z[r][a][b].Not(), z[r2][a][b2].Not(), w]); ws.append(w)
                    M.Add(sum(ws) == 3)
    # class symmetry: lex on block of orbit 6 (Q-line 1, row 0)
    for r in range(k-1):
        M.Add(sum(b*z[r][6][b] for b in range(g)) <= sum(b*z[r+1][6][b] for b in range(g)))
S = cp_model.CpSolver(); S.parameters.max_time_in_seconds = tl; S.parameters.num_workers = nw
t0 = time.time(); st = S.Solve(M)
print(f"cover {ci} k={k}: {S.StatusName(st)} {time.time()-t0:.1f}s", flush=True)
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    sol = [[[O[a] for a in range(108) if S.Value(z[r][a][b])] for b in range(g)] for r in range(k)]
    pickle.dump(sol, open(f"fix_{ci}_{k}.pkl", "wb"))
