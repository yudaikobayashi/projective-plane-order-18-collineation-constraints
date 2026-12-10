import sys, pickle
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from ortools.sat.python import cp_model
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
T, P3, covers = pickle.load(open("plex.pkl", "rb"))
m = cp_model.CpModel(); x = [m.NewIntVar(0, 3, "") for _ in P3]
for i in range(g):
    for j in range(g): m.Add(sum(x[k] for k, P in enumerate(P3) if j in P[i]) == 3)
class CB(cp_model.CpSolverSolutionCallback):
    def __init__(s): super().__init__(); s.n = 0
    def on_solution_callback(s): s.n += 1
cb = CB(); S = cp_model.CpSolver(); S.parameters.enumerate_all_solutions = True; S.parameters.num_workers = 1; S.parameters.max_time_in_seconds = 100
r = S.Solve(m, cb); print("cell-level classes (6 3-plexes, 3-fold):", S.StatusName(r), cb.n)
