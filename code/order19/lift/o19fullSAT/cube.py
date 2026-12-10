"""Cube-and-conquer runner for the full lift (encoding A, gen2, no lex SB: the cube itself breaks the multipliers).

Level 1: canonical (multiplier-minimal) skeletons of row A (skel.exe ... print).  Sound: every lift has a multiplier
image whose row-A skeleton is canonical.  Level 2 (optional --rowB): all labelled skeletons of row B (no symmetry left).
Each cube = exact sets of the big cells of the chosen rows (1-point cells and other rows free).

Resumable: results appended to OUTDIR/done.jsonl, finished cube ids skipped.  BelowNormal, W workers, per-cube limit.
usage: python -I cube.py KFILE IDX OUTDIR --rowA a [--rowB b] [--p 19] [--t SEC] [--w W] [--sample N] [--seed S]
       [--dual] [--proof]   (--proof: keep DRAT for UNSAT cubes and check with drat-trim)
"""
import sys, os, json, time, subprocess, argparse, random
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
import _prio
from gen2 import read_Ks, build, decode, check
from runb import DT

CAD = r'C:\Users\yudai\.elan\toolchains\leanprover--lean4---v4.37.0-rc1\bin\cadical.exe'
SKEL = os.path.join(HERE, 'skel.exe')


def skeletons(row, p, canonical):
    s = ''.join(map(str, row))
    if canonical:
        out = subprocess.run([SKEL, s, str(p), 'print'], capture_output=True, text=True).stdout
        res = []
        for line in out.split():
            sk = []
            for part in line.split(';'):
                j, xs = part.split(':')
                sk.append((int(j), [int(x) for x in xs.split(',')]))
            res.append(sk)
        return res
    from skel import row_skeletons
    return [[(j, list(xs)) for j, xs in sk] for sk in row_skeletons(row, p)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('kfile'); ap.add_argument('idx', type=int); ap.add_argument('outdir')
    ap.add_argument('--rowA', type=int, required=True); ap.add_argument('--rowB', type=int, default=None)
    ap.add_argument('--p', type=int, default=19); ap.add_argument('--t', type=int, default=600)
    ap.add_argument('--w', type=int, default=8); ap.add_argument('--sample', type=int, default=0)
    ap.add_argument('--seed', type=int, default=1); ap.add_argument('--dual', action='store_true')
    ap.add_argument('--proof', action='store_true')
    ap.add_argument('--rowC', type=int, default=None)
    ap.add_argument('--fixAB', default=None, help='"i,k": level 3 under this level-2 cube, cubes over row C')
    a = ap.parse_args()
    _prio.below_normal()
    K = read_Ks(a.kfile)[a.idx]
    p = a.p
    os.makedirs(a.outdir, exist_ok=True)
    LA = skeletons(K[a.rowA], p, True)
    LB = skeletons(K[a.rowB], p, False) if a.rowB is not None else [None]
    LC = skeletons(K[a.rowC], p, False) if a.rowC is not None else [None]
    if a.fixAB:
        fi, fk = map(int, a.fixAB.split(','))
        cubes = [(fi, fk, l) for l in range(len(LC))]
    else:
        cubes = [(i, k, 0) for i in range(len(LA)) for k in range(len(LB))]
    meta = dict(kfile=a.kfile, idx=a.idx, rowA=a.rowA, rowB=a.rowB, nA=len(LA), nB=len(LB), total=len(cubes), dual=a.dual, rowC=a.rowC, fixAB=a.fixAB)
    json.dump(meta, open(os.path.join(a.outdir, 'meta.json'), 'w'))
    print(json.dumps(meta), flush=True)
    if a.sample:
        cubes = random.Random(a.seed).sample(cubes, min(a.sample, len(cubes)))
    donef = os.path.join(a.outdir, 'done.jsonl')
    done = set()
    if os.path.exists(donef):
        for line in open(donef):
            r = json.loads(line); done.add((r['i'], r['k'], r.get('l', 0)))
    todo = [c for c in cubes if c not in done]
    pdir = os.path.join(a.outdir, 'tmp'); os.makedirs(pdir, exist_ok=True)

    def job(c):
        i, k, l = c
        lits = []
        F, P, info = build(K, p, a.dual, 0)
        for row, sk in ((a.rowA, LA[i]), (a.rowB, LB[k]), (a.rowC, LC[l])):
            if sk is None:
                continue
            for j, xs in sk:
                for x in range(1, p):
                    F.add([P[x, row, j]] if x in xs else [-P[x, row, j]])
        name = os.path.join(pdir, f'c{i}_{k}_{l}')
        F.write(name + '.cnf')
        cmd = [CAD, '-q', name + '.cnf'] + (['--binary=false', name + '.drat'] if a.proof else [])
        t1 = time.time()
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=a.t); code = r.returncode; out = r.stdout
        except subprocess.TimeoutExpired:
            code, out = 0, ''
        sec = time.time() - t1
        st = {10: 'SAT', 20: 'UNSAT'}.get(code, 'UNKNOWN')
        rec = dict(i=i, k=k, l=l, status=st, sec=round(sec, 1))
        if st == 'SAT':
            model = set(int(z) for line in out.splitlines() if line.startswith('v') for z in line[1:].split() if int(z) > 0)
            pi = decode(P, model, K, p)
            rec['check'] = check(K, p, pi)
            rec['pi'] = {x: pi[x] for x in pi}
        if a.proof and st == 'UNSAT':
            t2 = time.time()
            r2 = subprocess.run([DT, name + '.cnf', name + '.drat', '-t', '100000'], capture_output=True, text=True)
            rec['drat'] = 'VERIFIED' if 's VERIFIED' in r2.stdout else 'FAIL'
            rec['drat_sec'] = round(time.time() - t2, 1)
        for ext in ('.cnf', '.drat'):
            if os.path.exists(name + ext):
                os.remove(name + ext)
        return rec

    with ThreadPoolExecutor(a.w) as ex:
        for rec in ex.map(job, todo):
            with open(donef, 'a') as f:
                f.write(json.dumps(rec) + '\n')
            print(json.dumps({k: v for k, v in rec.items() if k != 'pi'}), flush=True)


if __name__ == '__main__':
    main()
