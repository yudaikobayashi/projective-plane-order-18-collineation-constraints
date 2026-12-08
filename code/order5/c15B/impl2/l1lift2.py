# impl2 lift, version 2: DFS over block-rows; each block-row choice = placements of its cells (gauge fixed
# on a spanning forest). Pruning (all monotone in the set of completed block-rows):
#  - column side: partial Gram G_S = B_S^T B_S, off-diagonal <= 5, lambda_max(P1 G_S P1) <= 18
#  - row side: delta <= 5 between completed rows (incl. within a block-row), principal (18I+5J-BB^T)_S >= 0
# Final: PSD both sides, r <= 13 (+disc) both sides. Written without reading lift.py / l2lin.py.
import sys, time, pickle, itertools
import numpy as np
from l1lift import placements, normal_placements, spanning_forest, final_checks

P27 = np.eye(27) - np.ones((27, 27)) / 27
OFF = 1 - np.eye(27)

def row_choices(rows, tree):
    cells = [(i, j, rows[i][j]) for i in range(9) for j in range(9) if rows[i][j]]
    per = {i: [] for i in range(9)}
    for idx, (i, j, c) in enumerate(cells):
        per[i].append((j, normal_placements(c) if idx in tree else placements(c)))
    ch = {}
    for i in range(9):
        mats = []
        for combo in itertools.product(*[o for _, o in per[i]]):
            M = np.zeros((3, 27), dtype=np.int64)
            for (j, _), pl in zip(per[i], combo):
                for a in range(3):
                    for b in range(3):
                        M[a, 3 * j + b] = pl[(b - a) % 3]
            H = M @ M.T
            if (H - np.diag(np.diag(H))).max() > 5: continue  # delta* within block-row
            mats.append(M)
        ch[i] = np.array(mats)
    return ch, cells

def run_class(rows, tlimit):
    cells = [(i, j, rows[i][j]) for i in range(9) for j in range(9) if rows[i][j]]
    tree = spanning_forest(cells)
    ch, _ = row_choices(rows, tree)
    # order block-rows: start from smallest choice lists
    order = sorted(range(9), key=lambda i: len(ch[i]))
    Gc = {i: np.einsum('kai,kaj->kij', ch[i], ch[i]) for i in range(9)}
    t0 = time.time()
    stats = {'nodes': 0, 'leaves': 0, 'psd': 0, 'rk': 0}
    out = []
    B = np.zeros((27, 27), dtype=np.int64)
    J5 = 18 * np.eye(27) + 5 * np.ones((27, 27))

    def dfs(lv, G, done):
        if time.time() - t0 > tlimit: raise TimeoutError
        stats['nodes'] += 1
        if lv == 9:
            stats['leaves'] += 1
            psd, rk, inv = final_checks(B)
            stats['psd'] += psd; stats['rk'] += rk
            if psd: out.append((B.copy(), rk, inv))
            return
        i = order[lv]
        Gs = G[None] + Gc[i]
        okc = ((Gs * OFF).max(axis=(1, 2)) <= 5)
        # row-side delta vs already completed block-rows
        if done:
            prev = np.concatenate([B[3 * d:3 * d + 3] for d in done])  # (3k,27)
            X = np.einsum('kaj,bj->kab', ch[i], prev)
            okc &= X.max(axis=(1, 2)) <= 5
        for c in np.nonzero(okc)[0]:
            Gn = Gs[c]
            if np.linalg.eigvalsh(P27 @ Gn @ P27)[-1] > 18 + 1e-9: continue
            B[3 * i:3 * i + 3] = ch[i][c]
            S = [x for d in done + [i] for x in range(3 * d, 3 * d + 3)]
            BS = B[S]
            if np.linalg.eigvalsh(J5[np.ix_(S, S)] - BS @ BS.T)[0] < -1e-9:
                B[3 * i:3 * i + 3] = 0; continue
            dfs(lv + 1, Gn, done + [i])
            B[3 * i:3 * i + 3] = 0

    dfs(0, np.zeros((27, 27), dtype=np.int64), [])
    return out, stats, len(tree), len(cells), [len(ch[i]) for i in range(9)]

if __name__ == '__main__':
    keep = pickle.load(open('l1_keep.pkl', 'rb'))
    tl = float(sys.argv[1]) if len(sys.argv) > 1 else 25
    sel = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else range(len(keep))
    log = open('l1lift2.log', 'a')
    allsurv = []
    for ci in sel:
        rows = keep[ci][0]
        t0 = time.time()
        try:
            out, st, nt, nc, nch = run_class(rows, tl)
        except TimeoutError:
            print(f'class {ci}: TIMEOUT', file=log, flush=True); continue
        for B, rk, inv in out: allsurv.append((ci, B, rk, inv))
        print(f'class {ci}: cells {nc} tree {nt} choices {nch} nodes {st["nodes"]} leaves {st["leaves"]} '
              f'PSD {st["psd"]} rank/disc(all leaves) {st["rk"]} PSD&rank {sum(r for _, r, _ in out)}  {time.time()-t0:.1f}s',
              file=log, flush=True)
    pickle.dump(allsurv, open('l1lift2_surv_%s.pkl' % (sys.argv[2].replace(',', '_') if len(sys.argv) > 2 else 'all'), 'wb'))
    print('done, PSD survivors', len(allsurv), file=log, flush=True)
