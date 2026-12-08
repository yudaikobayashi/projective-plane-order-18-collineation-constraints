# impl2 lift, version 3: level-by-level vectorized BFS over block-rows (same conditions as l1lift2.py).
import sys, time, pickle
import numpy as np
from l1lift import spanning_forest, final_checks
from l1lift2 import row_choices
import os as _os
RANK3 = _os.path.join('.', 'rank3.exe' if _os.name == 'nt' else 'rank3')

P27 = np.eye(27) - np.ones((27, 27)) / 27
OFF = (1 - np.eye(27)).astype(bool)

PP = np.zeros((27, 26), dtype=np.int64)
for _i in range(26): PP[_i, _i] = 1; PP[26, _i] = -1

def batch_rank_perp(G):
    """F3-rank of P^T G P for a batch of 27x27 integer matrices (full-batch masked elimination, int8)."""
    M = (np.einsum('ki,nkl,lj->nij', PP, G.astype(np.int64), PP) % 3).astype(np.int8)
    N, m, _ = M.shape
    rk = np.zeros(N, dtype=np.int64)
    ar = np.arange(N)
    rows = np.arange(m)[None, :]
    for c in range(m):
        cand = (M[:, :, c] != 0) & (rows >= rk[:, None])
        has = cand.any(axis=1)
        if not has.any(): continue
        p = np.where(has, np.argmax(cand, axis=1), rk.clip(max=m - 1))
        r = rk.clip(max=m - 1)
        rp = M[ar, p].copy(); rr = M[ar, r].copy()
        M[ar, r] = rp; M[ar, p] = rr          # swap (no-op where p == r)
        piv = M[ar, r]
        inv = np.where(piv[:, c] == 2, 2, 1).astype(np.int8)
        piv = (piv * inv[:, None]) % 3
        piv[~has] = 0
        M[ar, r] = np.where(has[:, None], piv, M[ar, r])
        f = M[:, :, c].copy()
        f[ar, r] = 0
        f[~has] = 0
        M = ((M - f[:, :, None] * piv[:, None, :]) % 3).astype(np.int8)
        rk += has
    return rk

def order_rows(rows, ch):
    cols = {i: {j for j in range(9) if rows[i][j]} for i in range(9)}
    order = [min(range(9), key=lambda i: len(ch[i]))]
    while len(order) < 9:
        used = set().union(*[cols[i] for i in order])
        rest = [i for i in range(9) if i not in order]
        order.append(max(rest, key=lambda i: (len(cols[i] & used), -len(ch[i]))))
    return order

def run_class(rows, tlimit, log=None):
    t0 = time.time()
    cells = [(i, j, rows[i][j]) for i in range(9) for j in range(9) if rows[i][j]]
    tree = spanning_forest(cells)
    ch, _ = row_choices(rows, tree)
    order = order_rows(rows, ch)
    Gc = {i: np.einsum('kai,kaj->kij', ch[i], ch[i]).astype(np.int16) for i in range(9)}
    # pairwise row-side compatibility: max over rows of block-row i choice c and block-row i' choice c' of inner product <= 5
    comp = {}
    for x in range(9):
        for y in range(x):
            i, i2 = order[x], order[y]
            X = np.einsum('caj,dbj->cdab', ch[i], ch[i2]).max(axis=(2, 3))
            comp[(x, y)] = X <= 5
    J5 = 18 * np.eye(27) + 5 * np.ones((27, 27))
    G = np.zeros((1, 27, 27), dtype=np.int16)
    idx = np.zeros((1, 0), dtype=np.int32)
    sizes = []
    for x in range(9):
        i = order[x]
        m = len(ch[i])
        newG, newI = [], []
        CH = 20000
        for s in range(0, len(G), CH):
            g = G[s:s + CH]; ii = idx[s:s + CH]
            ok = np.ones((len(g), m), dtype=bool)
            for y in range(x):
                ok &= comp[(x, y)].T[ii[:, y]]  # (n, m)
            a, c = np.nonzero(ok)
            if len(a) == 0: continue
            Gs = g[a] + Gc[i][c]
            good = np.where(OFF, Gs, 0).max(axis=(1, 2)) <= 5
            a, c, Gs = a[good], c[good], Gs[good]
            if len(a) == 0: continue
            lam = np.linalg.eigvalsh(P27 @ Gs.astype(np.float64) @ P27)[:, -1]
            good = lam <= 18 + 1e-9
            a, c, Gs = a[good], c[good], Gs[good]
            if len(a) == 0: continue
            # row-side principal PSD on completed rows
            rowsel = [r for y in range(x + 1) for r in range(3 * order[y], 3 * order[y] + 3)]
            Bp = np.zeros((len(a), 3 * (x + 1), 27))
            for y in range(x):
                Bp[:, 3 * y:3 * y + 3] = ch[order[y]][ii[a, y]]
            Bp[:, 3 * x:3 * x + 3] = ch[i][c]
            M = J5[np.ix_(rowsel, rowsel)][None] - Bp @ Bp.transpose(0, 2, 1)
            good = np.linalg.eigvalsh(M)[:, 0] >= -1e-9
            a, c, Gs = a[good], c[good], Gs[good]
            newG.append(Gs); newI.append(np.concatenate([ii[a], c[:, None].astype(np.int32)], axis=1))
            if time.time() - t0 > tlimit: raise TimeoutError
        if not newG:
            sizes.append(0); return [], sizes, len(tree), len(cells), [len(ch[k]) for k in range(9)]
        G = np.concatenate(newG); idx = np.concatenate(newI)
        sizes.append(len(G))
        if log: print(f'   level {x}: {len(G)}  {time.time()-t0:.1f}s', file=log, flush=True)
    # assemble all leaves; all of them already satisfy full PSD on both sides (complete G and all rows)
    N = len(idx)
    Ball = np.zeros((N, 27, 27), dtype=np.int8)
    for y in range(9):
        Ball[:, 3 * order[y]:3 * order[y] + 3] = ch[order[y]][idx[:, y]]
    out = []
    import subprocess, os
    fn = 'tmp_leaves_%d.bin' % os.getpid()
    Ball.tofile(fn)
    subprocess.run([RANK3, fn, fn + '.out'], check=True)
    rr = np.fromfile(fn + '.out', dtype=np.uint8).reshape(-1, 2).astype(int)
    os.remove(fn); os.remove(fn + '.out')
    rc_all, rr_all = rr[:, 0], rr[:, 1]
    for n in np.nonzero((rc_all <= 13) & (rr_all <= 13))[0]:
        psd, rk, inv = final_checks(Ball[n].astype(np.int64))   # exact re-check incl. disc
        out.append((Ball[n].astype(np.int64), psd, rk, inv))
    sizes.append(('rank<=13 both', int(((rc_all <= 13) & (rr_all <= 13)).sum()),
                  'r hist col', np.bincount(rc_all).tolist()))
    return out, sizes, len(tree), len(cells), [len(ch[k]) for k in range(9)]

if __name__ == '__main__':
    keep = pickle.load(open('l1_keep.pkl', 'rb'))
    tl = float(sys.argv[1])
    sel = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else list(range(len(keep)))
    log = open('l1lift3.log', 'a')
    res = []
    for ci in sel:
        t0 = time.time()
        try:
            out, sizes, nt, nc, nch = run_class(keep[ci][0], tl, log)
        except TimeoutError:
            print(f'class {ci}: TIMEOUT', file=log, flush=True); continue
        npsd = sum(o[1] for o in out); nrk = sum(o[2] for o in out); nb = sum(o[1] and o[2] for o in out)
        print(f'class {ci}: choices {nch} level sizes {sizes} leaves(PSD-pruned) {len(out)} PSD {npsd} '
              f'rank/disc {nrk} PSD&rank {nb}  {time.time()-t0:.1f}s', file=log, flush=True)
        res += [(ci,) + o for o in out]
        pickle.dump(res, open('l1lift3_res_%s.pkl' % '_'.join(map(str, sel)), 'wb'))
    print('done', file=log, flush=True)
