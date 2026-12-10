"""o19r4cut sample runner: level-2 cubes of r4#0 (rows 12,13) with optional extra proven constraints.
variants (comma list in --v):
  base : cube only (= gap/cube2.py without --hsb)
  ord  : S4 order on the labels of row 12 in columns 0..3 (x_0 < x_1 < x_2 < x_3)  [NOTES sec2, proved]
Resumable: OUTDIR/done.jsonl.  BelowNormal.
usage: python -I run.py OUTDIR --v ord --cubes i:k,... [--t 1800] [--w 7] [--proof]
"""
import sys, os, json, time, subprocess, argparse
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ('../o19fullSAT', '../o19Ksat', '../gap', '..'):
    sys.path.insert(0, os.path.join(HERE, d))
import _prio
from gen2 import read_Ks, decode, check
from cube import skeletons, CAD
from runb import DT
from cubesb import build_cube
KF = os.path.join(HERE, '..', 'o19rK', 'K_r4_all.txt')
p = 19; RA, RB = 12, 13


def add_ord(F, P, row=12, cols=(0, 1, 2, 3)):
    X = range(1, p)
    for c1, c2 in zip(cols, cols[1:]):
        for x in X:
            for y in X:
                if y <= x:
                    F.add([-P[x, row, c1], -P[y, row, c2]])


SHARED = (0, 1, 2, 3, 6, 7, 10, 12, 14, 16)
Z = set(range(1, p))


def pairings(skA, skB):
    """all (y4, x5, phi) solving R2(12,13) exactly given the big cells (NOTES sec3, proved equivalent)."""
    dA = dict(skA); dB = dict(skB)
    A4, A3, B4, B3 = set(dA[4]), set(dA[8]), set(dB[5]), set(dB[9])
    R12 = Z - A4 - A3; R13 = Z - B4 - B3
    out = []
    for y4 in sorted(R13 - A4):
        D1 = {(y4 - a) % p for a in A4}
        for x5 in sorted(R12 - B4):
            D2 = {(b - x5) % p for b in B4}
            if D1 & D2:
                continue
            xs = sorted(R12 - {x5}); ys = sorted(R13 - {y4})
            def rec(t, used, left, cur):
                if t == len(xs):
                    out.append((y4, x5, tuple(cur))); return
                x = xs[t]
                for y in ys:
                    if y in used:
                        continue
                    d = (y - x) % p
                    if d in left:
                        rec(t + 1, used | {y}, left - {d}, cur + [(x, y)])
            rec(0, frozenset(), frozenset(Z - D1 - D2), [])
    return out


def add_pair(F, P, prs, fix=None):
    """selector z_t per pairing; fix = index -> unit z_t (split mode). returns selector list."""
    zs = [F.new() for _ in prs]
    if not prs:
        F.add([]) if hasattr(F, 'add') else None
        return zs
    F.add(list(zs))
    for a in range(len(zs)):
        for b in range(a + 1, len(zs)):
            F.add([-zs[a], -zs[b]])
    by = {}
    for z, (y4, x5, phi) in zip(zs, prs):
        F.add([-z, P[y4, 13, 4]]); F.add([-z, P[x5, 12, 5]])
        by.setdefault(('y4', y4), []).append(z); by.setdefault(('x5', x5), []).append(z)
        for (x, y) in phi:
            by.setdefault((x, y), []).append(z)
            for c in SHARED:
                F.add([-z, -P[x, 12, c], P[y, 13, c]]); F.add([-z, -P[y, 13, c], P[x, 12, c]])
    for y in range(1, p):
        F.add([-P[y, 13, 4]] + by.get(('y4', y), []))
    for x in range(1, p):
        F.add([-P[x, 12, 5]] + by.get(('x5', x), []))
    for x in range(1, p):
        for y in range(1, p):
            for c in SHARED:
                if (x, 12, c) in P and (y, 13, c) in P:
                    F.add([-P[x, 12, c], -P[y, 13, c]] + by.get((x, y), []))
    if fix is not None:
        F.add([zs[fix]])
    return zs


def add_cpure(F, P, K):
    """column pure condition (dual of R1, proved: lines L_j and sigma^d L_j meet once):
    for each column j with a cell >= 2 and d = 1..9, exactly one (a, x) with x, x+d in S_aj."""
    m = len(K)
    for j in range(m):
        big = [a for a in range(m) if K[a][j] >= 2]
        if not big:
            continue
        for d in range(1, (p - 1) // 2 + 1):
            Rs = []
            for a in big:
                for x in range(1, p):
                    y = (x + d) % p
                    if y == 0:
                        continue
                    r = F.new(); u, w = P[x, a, j], P[y, a, j]
                    F.add([-r, u]); F.add([-r, w]); F.add([-u, -w, r]); Rs.append(r)
            F.eo(Rs)


def add_m11(F, P, K, rows=(12, 13, 14, 15, 16), minc=5):
    """column-free pair view (implied, proved NOTES sec4): for rows a<b, C = columns with K_aj = K_bj = 1,
    M[x,y] <-> exists j in C: x in S_aj, y in S_bj.  Then: AMO over y, AMO over x, AMO per difference y-x,
    sum M = |C|."""
    X = range(1, p)
    for ai, a in enumerate(rows):
        for b in rows[ai + 1:]:
            C = [j for j in range(len(K)) if K[a][j] == 1 and K[b][j] == 1]
            if len(C) < minc:
                continue
            M = {}
            for x in X:
                for y in X:
                    if x == y:
                        continue
                    m = F.new(); M[x, y] = m; ts = []
                    for j in C:
                        t = F.new(); u, w = P[x, a, j], P[y, b, j]
                        F.add([-t, u]); F.add([-t, w]); F.add([-u, -w, t]); F.add([-t, m]); ts.append(t)
                    F.add([-m] + ts)
            for x in X:
                F.amo([M[x, y] for y in X if y != x])
                F.amo([M[y, x] for y in X if y != x])
            for d in range(1, p):
                F.amo([M[x, (x + d) % p] for x in X if (x + d) % p != 0])
            F.exactly(list(M.values()), len(C))


def make(K, LA, LB, i, k, v, fix=None):
    F, P = build_cube(K, p, RA, LA[i], RB, LB[k], None)
    if 'ord' in v:
        add_ord(F, P)
    if 'pair' in v:
        add_pair(F, P, pairings(LA[i], LB[k]), fix)
    if 'cpure' in v:
        add_cpure(F, P, K)
    if 'm11' in v:
        add_m11(F, P, K)
    return F, P


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('outdir'); ap.add_argument('--v', default='base'); ap.add_argument('--cubes', required=True)
    ap.add_argument('--t', type=int, default=1800); ap.add_argument('--w', type=int, default=7)
    ap.add_argument('--proof', action='store_true'); ap.add_argument('--expand', action='store_true')
    a = ap.parse_args()
    _prio.below_normal()
    K = read_Ks(KF)[0]
    LA = skeletons(K[RA], p, True); LB = skeletons(K[RB], p, False)
    v = set(a.v.split(','))
    os.makedirs(a.outdir, exist_ok=True)
    if os.path.exists(a.cubes):
        cubes = [tuple(map(int, c.split(':'))) for c in open(a.cubes).read().replace('\n', ',').split(',') if c.strip()]
    else:
        cubes = [tuple(map(int, c.split(':'))) for c in a.cubes.split(',')]
    if a.expand:  # i:k -> i:k:t for every (12,13) pairing t (split mode, needs 'pair' in --v)
        cubes = [(i, k, t) for (i, k) in cubes for t in range(len(pairings(LA[i], LB[k])))]
    donef = os.path.join(a.outdir, 'done.jsonl'); done = set()
    if os.path.exists(donef):
        for line in open(donef):
            r = json.loads(line)
            if r['status'] != 'UNKNOWN' or r['sec'] >= a.t - 5:
                done.add((r['i'], r['k']) + ((r['t'],) if 't' in r else ()))
    todo = [c for c in cubes if c not in done]
    tmp = os.path.join(a.outdir, 'tmp'); os.makedirs(tmp, exist_ok=True)

    def job(c):
        i, k = c[:2]; t = c[2] if len(c) > 2 else None
        F, P = make(K, LA, LB, i, k, v, t)
        name = os.path.join(tmp, f'c{i}_{k}' + ('' if t is None else f'_{t}')); F.write(name + '.cnf')
        cmd = [CAD, '-q', name + '.cnf'] + (['--binary=false', name + '.drat'] if a.proof else [])
        t1 = time.time()
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=a.t); code = r.returncode; out = r.stdout
        except subprocess.TimeoutExpired:
            code, out = 0, ''
        rec = dict(i=i, k=k, **({} if t is None else {'t': t}), v=a.v, status={10: 'SAT', 20: 'UNSAT'}.get(code, 'UNKNOWN'), sec=round(time.time() - t1, 1))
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
