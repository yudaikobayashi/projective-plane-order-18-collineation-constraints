"""Level-2 cube-and-conquer for the full 0/1 lift (o19fullSAT encoding A) with in-cube symmetry breaking (cubesb.py).

Cubes: (multiplier-canonical big-cell skeleton of row A) x (labelled skeleton of row B)  [o19fullSAT/cube.py, sound].
New: --hsb adds the lex-leader of H = Stab_{Aut K}(rows A,B, big-cell columns of A,B) inside each cube [proved sound,
cubesb.py docstring].  Resumable: OUTDIR/done.jsonl (one line per finished cube); UNSAT cubes get a DRAT proof checked
by drat-trim when --proof (proof deleted after a VERIFIED check, kept on FAIL).  BelowNormal priority.
usage: python -I cube2.py KFILE IDX OUTDIR --rowA a --rowB b [--p 19] [--t SEC] [--w W] [--hsb] [--proof]
       [--sample N --seed S] [--conf default|unsat]
"""
import sys, os, json, time, subprocess, argparse, random
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'o19fullSAT')); sys.path.insert(0, os.path.join(HERE, '..'))
import _prio
from gen2 import read_Ks, decode, check
from cube import skeletons, CAD
from runb import DT
from cubesb import stab_AB, build_cube
CONFS = {'default': [], 'unsat': ['--unsat']}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('kfile'); ap.add_argument('idx', type=int); ap.add_argument('outdir')
    ap.add_argument('--rowA', type=int, required=True); ap.add_argument('--rowB', type=int, required=True)
    ap.add_argument('--p', type=int, default=19); ap.add_argument('--t', type=int, default=3600)
    ap.add_argument('--w', type=int, default=16); ap.add_argument('--hsb', action='store_true')
    ap.add_argument('--proof', action='store_true'); ap.add_argument('--sample', type=int, default=0)
    ap.add_argument('--seed', type=int, default=1); ap.add_argument('--conf', default='default')
    ap.add_argument('--cubes', default=None, help='comma list i:k to run only these')
    a = ap.parse_args()
    _prio.below_normal()
    K = read_Ks(a.kfile)[a.idx]; p = a.p
    os.makedirs(a.outdir, exist_ok=True)
    LA = skeletons(K[a.rowA], p, True); LB = skeletons(K[a.rowB], p, False)
    H = stab_AB(K, a.rowA, a.rowB) if a.hsb else []
    cubes = [(i, k) for i in range(len(LA)) for k in range(len(LB))]
    meta = dict(kfile=a.kfile, idx=a.idx, rowA=a.rowA, rowB=a.rowB, nA=len(LA), nB=len(LB), total=len(cubes),
                H=len(H) + 1 if a.hsb else 1, conf=a.conf, t=a.t)
    json.dump(meta, open(os.path.join(a.outdir, 'meta.json'), 'w')); print(json.dumps(meta), flush=True)
    if a.cubes:
        cubes = [tuple(map(int, c.split(':'))) for c in a.cubes.split(',')]
    elif a.sample:
        cubes = random.Random(a.seed).sample(cubes, min(a.sample, len(cubes)))
    donef = os.path.join(a.outdir, 'done.jsonl'); done = set()
    if os.path.exists(donef):
        for line in open(donef):
            r = json.loads(line)
            if r['status'] != 'UNKNOWN':
                done.add((r['i'], r['k']))
    todo = [c for c in cubes if c not in done]
    pdir = os.path.join(a.outdir, 'tmp'); os.makedirs(pdir, exist_ok=True)

    def job(c):
        i, k = c
        F, P = build_cube(K, p, a.rowA, LA[i], a.rowB, LB[k], H)
        name = os.path.join(pdir, f'c{i}_{k}')
        F.write(name + '.cnf')
        cmd = [CAD, '-q'] + CONFS[a.conf] + [name + '.cnf'] + (['--binary=false', name + '.drat'] if a.proof else [])
        t1 = time.time()
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=a.t); code = r.returncode; out = r.stdout
        except subprocess.TimeoutExpired:
            code, out = 0, ''
        rec = dict(i=i, k=k, status={10: 'SAT', 20: 'UNSAT'}.get(code, 'UNKNOWN'), sec=round(time.time() - t1, 1))
        if rec['status'] == 'SAT':
            model = set(int(z) for line in out.splitlines() if line.startswith('v') for z in line[1:].split() if int(z) > 0)
            pi = decode(P, model, K, p); rec['check'] = check(K, p, pi); rec['pi'] = {x: pi[x] for x in pi}
        keep = False
        if a.proof and rec['status'] == 'UNSAT':
            t2 = time.time()
            r2 = subprocess.run([DT, name + '.cnf', name + '.drat', '-t', '100000'], capture_output=True, text=True)
            rec['drat'] = 'VERIFIED' if 's VERIFIED' in r2.stdout else 'FAIL'
            rec['drat_sec'] = round(time.time() - t2, 1); keep = rec['drat'] != 'VERIFIED'
        if not keep:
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
