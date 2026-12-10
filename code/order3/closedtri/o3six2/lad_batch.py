"""Resumable: for each decomposition-orbit rep of a ladder config file (classes given), enumerate candidates (cached),
then ray3 (L1 Farkas certificate; if the L1 dual is infeasible the pair-covering LP is FEASIBLE).  done-records runsC/*.ray3.done
usage: lad_batch.py cfgfile classes(comma) worker nworkers"""
import sys, os, pickle, subprocess
os.chdir(os.path.dirname(os.path.abspath(__file__)))
cfg = sys.argv[1]; cls = [int(c) for c in sys.argv[2].split(",")]; w, nw = int(sys.argv[3]), int(sys.argv[4])
reps = pickle.load(open(cfg.replace(".pkl", "_orbreps.pkl"), "rb"))
jobs = [(ci, di) for ci in cls for di in reps[ci]]
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
from genlp import candidates
for k, (ci, di) in enumerate(jobs):
    if k % nw != w: continue
    tag = f"runsC/{os.path.splitext(cfg)[0]}_{ci}_{di}"
    if os.path.exists(tag + ".ray3.done"): continue
    if not os.path.exists(tag + "_cand.pkl"):
        rec = pickle.load(open(cfg, "rb"))[ci]; T, sols = rec[-2], rec[-1]
        QL = [list(T[t]) for t, mlt in enumerate(sols[di]) for _ in range(mlt)]
        pickle.dump(candidates(QL), open(tag + "_cand.pkl", "wb"))
    out = subprocess.run([sys.executable, "ray3.py", cfg, str(ci), str(di)], capture_output=True, text=True)
    print(out.stdout.strip() or ("ERR " + out.stderr[-300:]), flush=True)
