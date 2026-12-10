import subprocess, os, sys
os.chdir(os.path.dirname(os.path.abspath(__file__))); os.makedirs("runsJ", exist_ok=True)
jobs = [("6", "32", "1800", "eq"), ("6", "30", "3600", "eq"), ("6", "31", "3600", "eq"), ("6", "29", "3600")]
for j in jobs:
    done = "runsJ/" + "_".join(j) + ".done"
    if os.path.exists(done): continue
    out = subprocess.run([sys.executable, "jmax.py", *j], capture_output=True, text=True).stdout.strip()
    open(done, "w").write(out + "\n"); print(out, flush=True)
