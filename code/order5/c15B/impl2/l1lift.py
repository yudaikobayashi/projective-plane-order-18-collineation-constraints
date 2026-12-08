# impl2: own lift of the 18 layer-1 classes to 27x27 B (circulant blocks), gauge fixed by a spanning forest.
# Checks: delta <= 5 off-diagonal both sides (pruned during DFS), PSD of 18I+5J-B^TB and 18I+5J-BB^T,
# then r <= 13 (+ disc = 1 if r = 13) both sides (o5mod3). Written without reading lift.py / l2lin.py.
import sys, time, pickle, itertools
import numpy as np

T_OF = {1: (0, 1), 2: (1, 0), 3: (0, 2), 4: (1, 1), 5: (2, 0)}  # code -> (#2, #1)

def placements(code):
    t, o = T_OF[code]
    vals = [2] * t + [1] * o
    res = set()
    for pos in itertools.permutations(range(3), len(vals)):
        c = [0, 0, 0]
        for v, p in zip(vals, pos): c[p] = v
        res.add(tuple(c))
    return sorted(res)

def normal_placements(code):
    # representatives under rotation d -> d+k
    res = []
    for c in placements(code):
        rots = [tuple(c[(d + k) % 3] for d in range(3)) for k in range(3)]
        if c == max(rots): res.append(c)
    return res

def spanning_forest(cells):
    adj = {}
    for idx, (i, j, _) in enumerate(cells):
        adj.setdefault(('r', i), []).append((('c', j), idx))
        adj.setdefault(('c', j), []).append((('r', i), idx))
    seen, tree = set(), set()
    for v in adj:
        if v in seen: continue
        seen.add(v); stack = [v]
        while stack:
            x = stack.pop()
            for y, idx in adj[x]:
                if y not in seen:
                    seen.add(y); tree.add(idx); stack.append(y)
    return tree

P27 = np.eye(27) - np.ones((27, 27)) / 27

def rank_disc_f3(G):
    """rank and disc (1 or -1) of the symmetric form G (mod 3) restricted to 1-perp."""
    n = G.shape[0]
    P = np.zeros((n, n - 1), dtype=np.int64)
    for i in range(n - 1): P[i, i] = 1; P[n - 1, i] = -1
    M = ((P.T @ G @ P) % 3).astype(np.int64)
    m = M.shape[0]
    diag = []
    k = 0
    while True:
        # find pivot in the remaining block M[k:,k:]
        sub = M[k:, k:]
        if not sub.any(): break
        d = [i for i in range(k, m) if M[i, i] % 3]
        if not d:
            i, j = [(a, b) for a in range(k, m) for b in range(k, m) if M[a, b] % 3][0]
            # e_i <- e_i + e_j
            M[i, :] = (M[i, :] + M[j, :]) % 3
            M[:, i] = (M[:, i] + M[:, j]) % 3
            d = [i]
        p = d[0]
        M[[k, p], :] = M[[p, k], :]; M[:, [k, p]] = M[:, [p, k]]
        a = int(M[k, k]) % 3
        inv = 1 if a == 1 else 2
        for r in range(k + 1, m):
            if M[r, k] % 3:
                f = (int(M[r, k]) * inv) % 3
                M[r, :] = (M[r, :] - f * M[k, :]) % 3
                M[:, r] = (M[:, r] - f * M[:, k]) % 3
        diag.append(a); k += 1
    prod = 1
    for a in diag: prod = (prod * a) % 3
    return len(diag), (1 if prod == 1 else -1)

def run_class(rows, tlimit):
    cells = [(i, j, rows[i][j]) for i in range(9) for j in range(9) if rows[i][j]]
    tree = spanning_forest(cells)
    opts = [normal_placements(c) if idx in tree else placements(c) for idx, (i, j, c) in enumerate(cells)]
    ncells = len(cells)
    lastrow = {}; lastcol = {}
    for idx, (i, j, c) in enumerate(cells): lastrow[i] = idx; lastcol[j] = idx
    rowdone_at = {}; coldone_at = {}
    for i, idx in lastrow.items(): rowdone_at.setdefault(idx, []).append(i)
    for j, idx in lastcol.items(): coldone_at.setdefault(idx, []).append(j)
    B = np.zeros((27, 27), dtype=np.int64)
    donerows, donecols = [], []
    out = []; stats = {'nodes': 0, 'leaves': 0}
    t0 = time.time()

    def rowsok(i):
        R = list(range(3 * i, 3 * i + 3))
        for i2 in donerows + [i]:
            G = B[R] @ B[3 * i2:3 * i2 + 3].T
            if i2 == i:
                G = G - np.diag(np.diag(G))
            if G.max() > 5: return False
        S = [x for i2 in donerows + [i] for x in range(3 * i2, 3 * i2 + 3)]
        BS = B[S]
        if np.linalg.eigvalsh(P27 @ BS.T @ BS @ P27)[-1] > 18 + 1e-9: return False
        return True

    def colsok(j):
        C = list(range(3 * j, 3 * j + 3))
        for j2 in donecols + [j]:
            G = B[:, C].T @ B[:, 3 * j2:3 * j2 + 3]
            if j2 == j:
                G = G - np.diag(np.diag(G))
            if G.max() > 5: return False
        return True

    def dfs(k):
        if time.time() - t0 > tlimit: raise TimeoutError
        stats['nodes'] += 1
        if k == ncells:
            stats['leaves'] += 1
            psd, rk, inv = final_checks(B)
            stats['psd'] = stats.get('psd', 0) + psd
            stats['rk'] = stats.get('rk', 0) + rk
            if psd: out.append((B.copy(), rk, inv))
            return
        i, j, c = cells[k]
        for pl in opts[k]:
            for a in range(3):
                for b in range(3):
                    B[3 * i + a, 3 * j + b] = pl[(b - a) % 3]
            # monotone partial delta check (entries only grow): rows 3i..3i+2 vs all rows, cols 3j..3j+2 vs all cols
            R = B[3 * i:3 * i + 3]
            Hp = R @ B.T
            for a in range(3): Hp[a, 3 * i + a] = 0
            if Hp.max() > 5: continue
            C = B[:, 3 * j:3 * j + 3]
            Gp = C.T @ B
            for b in range(3): Gp[b, 3 * j + b] = 0
            if Gp.max() > 5: continue
            ok = True; addr = []; addc = []
            for i2 in rowdone_at.get(k, []):
                if not rowsok(i2): ok = False; break
                donerows.append(i2); addr.append(i2)
            if ok:
                for j2 in coldone_at.get(k, []):
                    if not colsok(j2): ok = False; break
                    donecols.append(j2); addc.append(j2)
            if ok: dfs(k + 1)
            for _ in addr: donerows.pop()
            for _ in addc: donecols.pop()
        B[3 * i:3 * i + 3, 3 * j:3 * j + 3] = 0

    dfs(0)
    return out, stats, len(tree), ncells

def final_checks(B):
    J = np.ones((27, 27))
    G = B.T @ B; H = B @ B.T
    psd_c = np.linalg.eigvalsh(18 * np.eye(27) + 5 * J - G)[0] >= -1e-9
    psd_r = np.linalg.eigvalsh(18 * np.eye(27) + 5 * J - H)[0] >= -1e-9
    rc, dc = rank_disc_f3(G); rr, dr = rank_disc_f3(H)
    rk_ok = rc <= 13 and rr <= 13 and (rc < 13 or dc == 1) and (rr < 13 or dr == 1)
    return bool(psd_c and psd_r), rk_ok, (rc, dc, rr, dr)

if __name__ == '__main__':
    keep = pickle.load(open('l1_keep.pkl', 'rb'))
    log = open('l1lift.log', 'w')
    allsurv = []
    for ci, k in enumerate(keep):
        rows = k[0]
        t0 = time.time()
        try:
            out, st, nt, nc = run_class(rows, float(sys.argv[1]) if len(sys.argv) > 1 else 25)
        except TimeoutError:
            print(f'class {ci}: TIMEOUT', file=log, flush=True); continue
        npsd = st.get('psd', 0); nrk = st.get('rk', 0); nboth = 0
        for B, rk, inv in out:
            allsurv.append((ci, B, rk, inv))
            nboth += rk
        print(f'class {ci}: cells {nc} tree {nt} dfs-nodes {st["nodes"]} delta-ok leaves {st["leaves"]} '
              f'PSD {npsd} rank/disc {nrk} both {nboth}  {time.time()-t0:.1f}s', file=log, flush=True)
    pickle.dump(allsurv, open('l1lift_surv.pkl', 'wb'))
    print('done, survivors', len(allsurv), file=log, flush=True)
