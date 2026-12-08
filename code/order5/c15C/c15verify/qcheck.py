# independent check of the stage-4 exclusions before the A^{-1} test: every PSD survivor B of a class that is NOT in
# alive_<k>.json must violate Proposition o5Q (A + 3(I+J)_12 ~ I_39 over Q) on some side.
# Own code: leading principal minors by fraction-free elimination (A > 0 => all minors > 0, A ~ <d1, d1 d2, ..., d26 d27>),
# own Hilbert symbols at odd p. Certificate per B: side and either 'det' (det A not in 13 Q^2) or an odd prime p with eps_p(A) = -1.
# Candidate primes are taken from the first program's s4 output (hints only); if no hint works, all odd primes of the minors are tried.
# usage: python qcheck.py k [maxsec]  -> q_<k>.jsonl (resumable)
import os, sys, json, time
from math import isqrt
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, ".."); import _prio; _prio.below_normal()
import vlib

def leading_minors(A):
    n = len(A); M = [[int(x) for x in r] for r in A]; prev = 1; d = []
    for k in range(n):
        if M[k][k] <= 0: return None  # not positive definite
        d.append(M[k][k])
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return d  # d[k] = det of leading (k+1)x(k+1) minor

def vp(x, p):
    v = 0
    while x % p == 0: x //= p; v += 1
    return v, x

def leg(u, p):
    r = pow(u % p, (p - 1) // 2, p)
    return 1 if r == 1 else -1

def hilbert(a, b, p):  # odd p, nonzero integers a, b
    al, u = vp(a, p); be, v = vp(b, p)
    s = -1 if (al * be * ((p - 1) // 2)) % 2 else 1
    if be % 2: s *= leg(u, p)
    if al % 2: s *= leg(v, p)
    return s

def eps(diag, p):
    s = 1
    for i in range(len(diag)):
        for j in range(i + 1, len(diag)):
            s *= hilbert(diag[i], diag[j], p)
    return s

def diag_of(d):
    return [d[0]] + [d[k - 1] * d[k] for k in range(1, len(d))]

def small_primes_of(xs, bound=10**6):
    ps = set()
    for x in xs:
        x = abs(x); q = 3
        while x % 2 == 0: x //= 2
        while q * q <= x and q < bound:
            while x % q == 0: ps.add(q); x //= q
            q += 2
        if x > 1: ps.add(x)  # may be composite if > bound^2; then flagged
    return ps

def certificate(B, hints):
    out = {}
    for s in 'td':
        A = vlib.A_of(B, s); d = leading_minors(A)
        if d is None: return {'side': s, 'cert': 'not PD'}
        det = d[-1]
        if isqrt(13 * det) ** 2 != 13 * det: return {'side': s, 'cert': 'det'}
        D = diag_of(d)
        for p in hints:
            if p > 2 and eps(D, p) == -1: return {'side': s, 'cert': p}
        out[s] = D
    for s in 'td':
        D = out[s]
        for p in sorted(small_primes_of(D)):
            if p > 2 and eps(D, p) == -1: return {'side': s, 'cert': p, 'fallback': True}
    return {'cert': None}

if __name__ == '__main__':
    SRC = {41: 'c15heavy', 44: 'c15heavy', 79: 'c15heavy', 51: 'c15heavy', 75: 'c15heavy'}
    k = int(sys.argv[1]); maxsec = float(sys.argv[2]) if len(sys.argv) > 2 else 570
    d = '../' + SRC[k] + '/'
    U = np.load(d + f'uniq_{k}.npy', mmap_mode='r'); al = set(json.load(open(d + f'alive_{k}.json')))
    S4 = {}
    for l in open(d + f's4_{k}.jsonl'):
        r = json.loads(l); S4[r['i']] = sorted(set(x for s in 'td' for x in (r[s]['D3norm_fail'] if isinstance(r[s]['D3norm_fail'], list) else [])))
    assert len(S4) == len(U)
    fn = f'q_{k}.jsonl'; done = set()
    if os.path.exists(fn):
        for l in open(fn):
            try: done.add(json.loads(l)['i'])
            except Exception: pass
    t0 = time.time()
    with open(fn, 'a') as f:
        for i in range(len(U)):
            if i in al or i in done: continue
            if time.time() - t0 > maxsec: print(k, 'paused', len(done), flush=True); sys.exit(3)
            r = certificate(np.array(U[i]), S4[i]); r['i'] = i
            f.write(json.dumps(r) + '\n'); f.flush(); done.add(i)
    print(k, 'done', len(done), flush=True)
