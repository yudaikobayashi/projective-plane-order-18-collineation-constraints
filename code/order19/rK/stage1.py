"""Stage-1 driver (resumable, BelowNormal, parallel): builds cls_R{R}_N{N}.txt with gen7.exe by the projection
reduction, splitting large (R,N) into chunks over (m, d-range) and merging (dedup by canonical form, |Stab| checked).
A chunk is done iff its output file ends with a '# done' line.  usage: python stage1.py R N1 N2 nworkers [chunk]"""
import subprocess, sys, os
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import _prio; _prio.below_normal()
R, N1, N2, nw = map(int, sys.argv[1:5]); CH = int(sys.argv[5]) if len(sys.argv) > 5 else 200
os.makedirs('s1', exist_ok=True)
def ndata(fn): return sum(1 for l in open(fn) if l.strip() and not l.startswith('#'))
def isdone(fn): return os.path.exists(fn) and any(l.startswith('# done') for l in open(fn))
def run(job):
    N, m, lo, hi, out = job
    if isdone(out): return
    p = subprocess.run(['./gen7.exe', str(R), str(N), out, str(m), str(m), str(lo), str(hi)], capture_output=True, text=True, creationflags=0x4000)
    print(out, p.returncode, p.stdout.strip(), p.stderr.strip()[:200], flush=True)
for N in range(N1, N2 + 1):
    final = f'cls_R{R}_N{N}.txt'
    if isdone(final): print(final, 'exists'); continue
    jobs = []
    for m in range(1, N):
        L = N - m
        if L < 2 * (R - 1): continue
        src = f'cls_R{R-1}_N{L}.txt'
        if not os.path.exists(src): sys.exit('missing ' + src)
        nd = ndata(src)
        for lo in range(0, nd, CH): jobs.append((N, m, lo, min(nd, lo + CH), f's1/R{R}_N{N}_m{m}_{lo}.txt'))
    with ThreadPoolExecutor(nw) as ex: list(ex.map(run, jobs))
    if not all(isdone(j[4]) for j in jobs): sys.exit(f'N={N}: some chunk not done')
    cls = {}; cand = canon = 0
    for j in jobs:
        for l in open(j[4]):
            if l.startswith('# done'):
                w = l.split(); cand += int(w[w.index('cand') + 1]); canon += int(w[w.index('canon') + 1]); continue
            if not l.strip(): continue
            c, st = l.split()
            if c in cls and cls[c] != st: sys.exit('STAB MISMATCH ' + c)
            cls[c] = st
    with open(final + '.tmp', 'w') as f:
        for c in sorted(cls): f.write(f'{c} {cls[c]}\n')
        f.write(f'# done R {R} N {N} merged chunks {len(jobs)} cand {cand} canon {canon} classes {len(cls)}\n')
    os.replace(final + '.tmp', final)
    print(final, 'classes', len(cls), 'cand', cand, 'canon', canon, flush=True)
