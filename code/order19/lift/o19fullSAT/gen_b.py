"""o19fullSAT encoding B (independent second encoding; shares no code with gen2.py / o19Ksat).

Variables s[a,j,x] = [x in S_aj]  (a = point orbit, j = line orbit, x in Z_p^*, only K_aj > 0).
Constraints (R1 + R2 + injectivity, the o19cells / check4 formulation):
  row partition   : for each a, x: exactly one j with s[a,j,x]
  column (inject.): for each j, x: exactly one a with s[a,j,x]
  sizes           : |S_aj| = K_aj        (pysat totalizer)
  differences     : for each a <= b and d in Z_p^* (a = b: d = 1..(p-1)/2):
                    exactly one (j, x) with s[a,j,x] and s[b,j,x+d]   (x, x+d != 0), via pair variables
                    w <-> s[a,j,x] & s[b,j,x+d] and a pysat 'equals 1' (seqcounter).
No symmetry breaking except an optional cube (canonical row skeleton, see skel.py) given as --cube JSON.
usage: python gen_b.py KFILE IDX OUT.cnf --p P [--cube CUBEJSON]
"""
import sys, re, json, argparse
from pysat.card import CardEnc, EncType
from pysat.formula import CNF, IDPool


def load(fn, idx):
    Ks = []
    for line in open(fn):
        toks = re.findall(r'[0-9]+', line)
        for L in sorted({len(t) for t in toks}, reverse=True):
            rows = [t for t in toks if len(t) == L]
            if len(rows) == L and L >= 3:
                Ks.append([[int(c) for c in r] for r in rows])
                break
    return Ks[idx]


def encode(K, p, cube=None):
    m = len(K)
    pool = IDPool()
    s = lambda a, j, x: pool.id(('s', a, j, x))
    cnf = CNF()
    X = range(1, p)
    sup = [(a, j) for a in range(m) for j in range(m) if K[a][j] > 0]
    for (a, j) in sup:
        for x in X:
            s(a, j, x)

    def card(lits, k):
        enc = CardEnc.equals(lits=lits, bound=k, top_id=pool.top, encoding=EncType.seqcounter if k <= 1 else EncType.totalizer)
        for c in enc.clauses:
            cnf.append(c)
        pool.top = max(pool.top, enc.nv)

    for a in range(m):
        for x in X:
            card([s(a, j, x) for j in range(m) if K[a][j]], 1)
    for j in range(m):
        for x in X:
            card([s(a, j, x) for a in range(m) if K[a][j]], 1)
    for (a, j) in sup:
        card([s(a, j, x) for x in X], K[a][j])
    for a in range(m):
        for b in range(a, m):
            ds = range(1, (p - 1) // 2 + 1) if a == b else range(1, p)
            for d in ds:
                ws = []
                for j in range(m):
                    if not (K[a][j] and K[b][j]):
                        continue
                    for x in X:
                        y = (x + d) % p
                        if y == 0:
                            continue
                        w = pool.id(('w', a, b, d, j, x))
                        u, v = s(a, j, x), s(b, j, y)
                        cnf.append([-w, u]); cnf.append([-w, v]); cnf.append([w, -u, -v])
                        ws.append(w)
                if not ws:
                    cnf.append([])
                else:
                    card(ws, 1)
    if cube:
        # cube: list of (a, j, [x...]) meaning S_aj == set exactly
        for a, j, xs in cube:
            for x in X:
                cnf.append([s(a, j, x)] if x in xs else [-s(a, j, x)])
    return cnf, pool


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('kfile'); ap.add_argument('idx', type=int); ap.add_argument('out')
    ap.add_argument('--p', type=int, default=19)
    ap.add_argument('--cube', default=None)
    a = ap.parse_args()
    K = load(a.kfile, a.idx)
    cube = json.loads(a.cube) if a.cube else None
    cnf, pool = encode(K, a.p, cube)
    cnf.to_file(a.out)
    print(json.dumps({'vars': cnf.nv, 'clauses': len(cnf.clauses)}))
