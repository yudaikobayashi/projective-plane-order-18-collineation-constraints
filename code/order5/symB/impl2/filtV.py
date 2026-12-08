# dedupe raw triples to structural orbits, own filters, compare with impl1 data (B_*.json, F_*.json, C_*.json).
import prio, sys, json, time
from fractions import Fraction
import numpy as np
from grp import group, buildB
from canonpy import canon

name = sys.argv[1]; tag = 'Z9' if name == 'Z9' else 'Z3^2'
add, neg, auts, chars = group(name)
I = np.eye(27, dtype=np.int64); J = np.ones((27, 27), dtype=np.int64)
t0 = time.time()

def f3_rank_disc(G):
    P = np.zeros((27, 26), dtype=np.int64)
    for k in range(26): P[k, k] = 1; P[26, k] = -1
    M = [[int(v) % 3 for v in row] for row in (P.T @ G @ P)]
    n = 26; diag = []; idx = list(range(n))
    M = [r[:] for r in M]
    alive = set(range(n))
    while True:
        piv = next((i for i in alive if M[i][i] % 3), None)
        if piv is None:
            pr = next(((i, j) for i in alive for j in alive if i != j and M[i][j] % 3), None)
            if pr is None: break
            i, j = pr  # row/col i += row/col j
            for k in range(n): M[i][k] = (M[i][k] + M[j][k]) % 3
            for k in range(n): M[k][i] = (M[k][i] + M[k][j]) % 3
            piv = i
            assert M[i][i] % 3
        p = M[piv][piv]; diag.append(p); alive.discard(piv)
        inv = 1 if p == 1 else 2
        for i in alive:
            f = M[i][piv] * inv % 3
            if f:
                for k in range(n): M[i][k] = (M[i][k] - f * M[piv][k]) % 3
        for i in alive: M[i][piv] = M[piv][i] = 0
    disc = 1
    for d in diag: disc = disc * d % 3
    return len(diag), (1 if disc == 1 else -1)

def bareiss_det(A):
    M = [[int(x) for x in r] for r in A]; n = len(M); sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if M[i][k] != 0), None)
            if sw is None: return 0
            M[k], M[sw] = M[sw], M[k]; sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]

def psd_exact(A):
    M = [[Fraction(int(x)) for x in r] for r in A]; n = len(M)
    for k in range(n):
        if M[k][k] < 0: return False
        if M[k][k] == 0:
            if any(M[k][j] != 0 for j in range(k, n)): return False
            continue
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            if f:
                for j in range(k, n): M[i][j] -= f * M[k][j]
    return True

def isqrt_sq(x):
    import math
    r = math.isqrt(x); return r * r == x

def check(B):
    res = {}
    for side, G in (('t', B.T @ B), ('d', B @ B.T)):
        off = G[~np.eye(27, dtype=bool)]
        res['delta_' + side] = int(off.max())
        a = 5 - G; np.fill_diagonal(a, 0)
        res['c2_' + side] = int((a * (a - 1) // 2).sum(1).max())
        A = 18 * I + 5 * J - G
        ev = np.linalg.eigvalsh(A.astype(float)).min()
        res['psd_' + side] = True if ev > 1e-6 else (False if ev < -1e-6 else psd_exact(A))
        r, d = f3_rank_disc(G); res['r_' + side] = r; res['disc_' + side] = d
    A = 18 * I + 5 * J - B.T @ B
    res['det'] = bareiss_det(A)
    D = res['det']; q = 3 ** 12 * 13
    res['h4'] = D == 0 or (D > 0 and D % q == 0 and isqrt_sq(D // q))
    return res

def mod3ok(r):
    return all(r['r_' + s] <= 13 and (r['r_' + s] < 13 or r['disc_' + s] == 1) for s in 'td')

# ---- mine ----
W = np.load('words_%s.npy' % name); raw = np.load('raw_%s.npy' % name)
Cm = canon(name, W[raw].reshape(-1, 81))
keys, first = np.unique(Cm, axis=0, return_index=True)
mine = {tuple(map(int, k)): raw[i] for k, i in zip(keys, first)}
print(name, 'raw', len(raw), 'orbits (delta+PSD float)', len(mine), round(time.time() - t0, 1), flush=True)

# ---- theirs (data only) ----
TW = np.load('../impl1/W_%s.npy' % tag); TB = json.load(open('../impl1/B_%s.json' % tag))
TT = np.array([np.concatenate([TW[t] for t in tr]) for tr in TB])
Ct = canon(name, TT)
theirs = {}
for k, tr in zip(map(lambda r: tuple(map(int, r)), Ct), TB): theirs.setdefault(k, []).append(tr)
print('theirs: entries', len(TB), 'orbits', len(theirs), 'same set as mine:', set(theirs) == set(mine),
      'mine-theirs', len(set(mine) - set(theirs)), 'theirs-mine', len(set(theirs) - set(mine)), flush=True)

# ---- filters on my orbit reps ----
out = []
stage = dict(orbits=0, delta_psd_exact=0, c2=0, mod3=0, h4=0)
rdist = {}
for k, tr in mine.items():
    B = buildB([W[t] for t in tr], add, neg)
    # (F3) both sides
    assert all(sorted(row[row > 0]) == [1, 1, 2, 2] for row in B) and all(sorted(c[c > 0]) == [1, 1, 2, 2] for c in B.T)
    stage['orbits'] += 1
    r = check(B)
    if not (r['delta_t'] <= 5 and r['delta_d'] <= 5 and r['psd_t'] and r['psd_d']): continue
    stage['delta_psd_exact'] += 1
    if not (r['c2_t'] <= 195 and r['c2_d'] <= 195): continue
    stage['c2'] += 1
    rk = (r['r_t'], r['r_d'])
    if r['r_t'] <= 13 and r['r_d'] <= 13:
        rdist.setdefault(str(rk) + ('' if mod3ok(r) else 'x'), 0); rdist[str(rk) + ('' if mod3ok(r) else 'x')] += 1
    if not mod3ok(r): continue
    stage['mod3'] += 1
    if not r['h4']: continue
    stage['h4'] += 1
    r['key'] = list(k); r['words'] = [W[t].tolist() for t in tr]; r['det'] = str(r['det'])
    out.append(r)
print('stages (orbits):', stage, flush=True)
print('rank distribution (r<=13 both sides; x = disc fails):', rdist)
json.dump(out, open('surv_%s.json' % name, 'w'))

# ---- compare with their survivors ----
TF = json.load(open('../impl1/F_%s.json' % tag))
okF = [f for f in TF if f['okdisc'] and f['h4']]
TT2 = np.array([np.concatenate([TW[t] for t in f['trip']]) for f in okF])
Cs = set(map(lambda r: tuple(map(int, r)), canon(name, TT2)))
mys = set(tuple(o['key']) for o in out)
print('their r<=13 entries', len(TF), 'passing disc&H4', len(okF), '-> orbits', len(Cs), '; mine', len(mys), 'equal:', Cs == mys)
TC = json.load(open('../impl1/C_%s.json' % tag))
TT3 = np.array([np.concatenate([TW[t] for t in c['trip']]) for c in TC])
Cc = set(map(lambda r: tuple(map(int, r)), canon(name, TT3)))
print('their classes', len(TC), '-> structural orbits', len(Cc), 'subset of mine:', Cc <= mys)
print('time', round(time.time() - t0, 1))
