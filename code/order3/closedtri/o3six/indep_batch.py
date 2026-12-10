import subprocess, os, sys
os.chdir(os.path.dirname(os.path.abspath(__file__)))
for ci in (1, 8, 9, 22, 40, 63):
    done = f"runs/indep_{ci:02d}.done"
    if os.path.exists(done): continue
    out = subprocess.run([sys.executable, "indep.py", f"runs/cert_{ci:02d}.pkl"], capture_output=True, text=True).stdout.strip()
    open(done, "w").write(out + "\n"); print(out, flush=True)
open("runs/INDEP_DONE", "w").write("ok\n")
