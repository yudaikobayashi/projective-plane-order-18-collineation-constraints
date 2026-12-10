import subprocess, os, sys
os.chdir(os.path.dirname(os.path.abspath(__file__))); os.makedirs("runsL", exist_ok=True)
for h in range(8, 14):
    for script in ("dfs2.py", "compl.py"):
        done = f"runsL/{script[:-3]}_{h}.done"
        if os.path.exists(done): continue
        out = subprocess.run([sys.executable, script, str(h)], capture_output=True, text=True)
        open(done, "w").write(out.stdout.strip() + ("\nERR " + out.stderr[-500:] if out.returncode else "") + "\n"); print(out.stdout.strip(), flush=True)
