"""Run encoding B (gen_b) with CaDiCaL; optional DRAT + drat-trim check.  BelowNormal, hard time limit.
usage: python -I runb.py KFILE IDX --p P [--t SEC] [--cube JSON] [--drat] [--tag TAG] [--out runs_b.jsonl]
"""
import sys, os, json, time, subprocess, argparse
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
import _prio
from gen_b import load, encode

CAD = r'C:\Users\yudai\.elan\toolchains\leanprover--lean4---v4.37.0-rc1\bin\cadical.exe'
DT = os.path.join(HERE, '..', '..', 'agents', 'ord7', 'tools', 'drat-trim.exe')


def run_drat(cnf_path, t, drat=False):
    """returns status, solve sec, drat-trim verdict, check sec"""
    prf = cnf_path[:-4] + '.drat'
    cmd = [CAD, '-q', cnf_path] + (['--binary=false', prf] if drat else [])
    t1 = time.time()
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=t); code = r.returncode
    except subprocess.TimeoutExpired:
        code = 0
    sec = time.time() - t1
    st = {10: 'SAT', 20: 'UNSAT'}.get(code, 'UNKNOWN')
    ver, csec = None, None
    if drat and st == 'UNSAT':
        t2 = time.time()
        try:
            r = subprocess.run([DT, cnf_path, prf, '-t', str(max(4 * t, 20000))], capture_output=True, text=True, timeout=max(4 * t, 3600))
            ver = 'VERIFIED' if 's VERIFIED' in r.stdout else 'FAIL'
        except subprocess.TimeoutExpired:
            ver = 'TIMEOUT'
        csec = time.time() - t2
    if os.path.exists(prf):
        os.remove(prf)
    return st, sec, ver, csec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('kfile'); ap.add_argument('idx', type=int)
    ap.add_argument('--p', type=int, default=19); ap.add_argument('--t', type=int, default=600)
    ap.add_argument('--cube', default=None); ap.add_argument('--drat', action='store_true')
    ap.add_argument('--tag', default=''); ap.add_argument('--out', default=os.path.join(HERE, 'runs_b.jsonl'))
    a = ap.parse_args()
    _prio.below_normal()
    K = load(a.kfile, a.idx)
    cnf, _ = encode(K, a.p, json.loads(a.cube) if a.cube else None)
    os.makedirs(os.path.join(HERE, 'proofs'), exist_ok=True)
    path = os.path.join(HERE, 'proofs', f'b_{os.getpid()}.cnf')
    cnf.to_file(path)
    st, sec, ver, csec = run_drat(path, a.t, a.drat)
    os.remove(path)
    rec = dict(enc='B', kfile=os.path.basename(a.kfile), idx=a.idx, p=a.p, tag=a.tag, status=st, sec=round(sec, 1),
               drat=ver, drat_sec=None if csec is None else round(csec, 1), vars=cnf.nv, clauses=len(cnf.clauses))
    with open(a.out, 'a') as f:
        f.write(json.dumps(rec) + '\n')
    print(json.dumps(rec), flush=True)


if __name__ == '__main__':
    main()
