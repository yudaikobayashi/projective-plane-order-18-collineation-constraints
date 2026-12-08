# own enumeration of the family B[(i,g),(j,h)] = b_ij(h-g) with delta<=5 (both sides) and A PSD.
# words = rows orbits (3 blocks of 9). Enumerate: w0 = orbit rep of its word under the column group H,
# w1 < w2 arbitrary words mod row shift. Output raw triples (not deduplicated) -> canon.c.
import prio
import sys, itertools, time, json
import numpy as np
from grp import group

name = sys.argv[1]
add, neg, auts, chars = group(name)
TOL = 1e-7
t0 = time.time()

# ---- all words ----
pos = list(range(27))
Wl = []
for two in itertools.combinations(pos, 2):
    rest = [p for p in pos if p not in two]
    for one in itertools.combinations(rest, 2):
        w = np.zeros(27, dtype=np.int8); w[list(two)] = 2; w[list(one)] = 1; Wl.append(w)
W = np.array(Wl).reshape(-1, 3, 9).astype(np.int16)
N = len(W)
# shifted[n, t, j, x] = w_j(x + t)
SH = W[:, :, add]  # shape (n, 3, 9(x), 9(t)) : w_j(add[x,t]) = w_j(x+t)
SH = SH.transpose(0, 3, 1, 2)  # (n, t, j, x)
# row autocorrelation: R(t) = sum_{j,x} w_j(x) w_j(x+t)
auto = np.einsum('njx,ntjx->nt', W, SH)
ok = (auto[:, 1:] <= 5).all(1) & (auto[:, 0] == 10)
# column correlation tensor C[j,j',t] = sum_y w_j(y) w_j'(y+t)
CC = np.einsum('njy,ntky->njkt', W, SH)  # (n, j, j', t)
offd = np.ones((3, 3, 9), bool)
for j in range(3): offd[j, j, 0] = False
ok &= (CC[:, offd] <= 5).all(1)
# Fourier
FT = np.einsum('njx,kx->nkj', W.astype(complex), chars)  # (n, k, j)
nrm = (np.abs(FT) ** 2).sum(2)  # (n,k)
ok &= (nrm[:, 1:] <= 18 + TOL).all(1) & (nrm[:, 0] <= 24 + TOL)
print(name, 'words', N, 'single-word ok', int(ok.sum()))
# shift-class reps: code of word = base-3 over 27 entries (block 0 first)
P3 = 3 ** np.arange(26, -1, -1, dtype=np.int64)
code = (W.reshape(N, 27).astype(np.int64) * P3).sum(1)
shcode = (SH.reshape(N, 9, 27).astype(np.int64) * P3).sum(2)  # code of each uniform shift
isrep = code == shcode.min(1)
keep = np.nonzero(ok & isrep)[0]
print('shift-class reps', len(keep))
W = W[keep]; SH = SH[keep]; CC = CC[keep]; FT = FT[keep]; code = code[keep]; n = len(W)
cnt = np.stack([(W == 2).sum(2), (W == 1).sum(2)], 2)  # (n, j, 2)
S = W.sum(2)  # block sums (n, 3)
CCo = CC[:, offd].astype(np.int16)  # (n, 80)

# ---- word orbit reps under H = (block shifts) x Aut x S3 (block perms) ----
# block code minimised over shifts, after aut; word canonical = min over (aut, perm) of tuple
P9 = 3 ** np.arange(8, -1, -1, dtype=np.int64)
def word_canon(Wa):  # Wa (m,3,9) -> canonical int code
    best = None
    for a in auts:
        inv = np.argsort(a)  # new[a[x]] = old[x]  => new[y] = old[inv[y]]
        Wa2 = Wa[:, :, inv]
        bc = np.stack([(Wa2[:, :, add[:, t]].astype(np.int64) * P9).sum(2) for t in range(9)], 2).min(2)  # (m,3)
        for p in itertools.permutations(range(3)):
            c = bc[:, p[0]] * 3 ** 18 + bc[:, p[1]] * 3 ** 9 + bc[:, p[2]]
            best = c if best is None else np.minimum(best, c)
    return best
wc = word_canon(W)
reps = {}
for idx in range(n):
    reps.setdefault(int(wc[idx]), idx)
print('word orbits', len(reps), 'time', round(time.time() - t0, 1))

# ---- triples ----
def rowcross(a, Bidx):
    # max_t sum_{j,x} w_a,j(x) w_b,j(x+t)  for all b in Bidx
    return np.einsum('jx,ntjx->nt', W[a], SH[Bidx]).max(1)

out = []
nchk = 0
for key, r in sorted(reps.items()):
    # pair (r, w1) conditions
    cand = np.arange(n)
    m = (rowcross(r, cand) <= 5)
    m &= ((CCo[r] + CCo) <= 5).all(1)
    m &= ((cnt[r] + cnt) <= 2).all((1, 2))
    # pair PSD per character: 2x3 matrix
    for k in range(9):
        a = FT[r, k]; b = FT[:, k]
        g11 = (abs(a) ** 2).sum(); g22 = (np.abs(b) ** 2).sum(1); g12 = (np.conj(b) * a).sum(1)
        if k == 0:
            # [[g11,g12],[g12,g22]] <= 18 I + 6 J
            m11 = 24 - g11; m22 = 24 - g22; m12 = 6 - g12.real
            m &= (m11 >= -TOL) & (m22 >= -TOL) & (m11 * m22 - m12 ** 2 >= -1e-6)
        else:
            lmax = (g11 + g22) / 2 + np.sqrt(((g11 - g22) / 2) ** 2 + np.abs(g12) ** 2)
            m &= lmax <= 18 + TOL
    L = np.nonzero(m)[0]
    for ii, x in enumerate(L):
        y = L[ii + 1:]
        if len(y) == 0: continue
        mm = (cnt[r] + cnt[x] + cnt[y] == 2).all((1, 2))
        y = y[mm]
        if len(y) == 0: continue
        mm = ((CCo[r] + CCo[x] + CCo[y]) <= 5).all(1)
        y = y[mm]
        if len(y) == 0: continue
        mm = rowcross(x, y) <= 5
        y = y[mm]
        if len(y) == 0: continue
        # full PSD: per k, 3x3 matrix M rows = (r,x,y)
        M = np.stack([np.broadcast_to(FT[r], (len(y), 9, 3)), np.broadcast_to(FT[x], (len(y), 9, 3)), FT[y]], 2)  # (m,k,i,j)
        G = M @ np.conj(M.transpose(0, 1, 3, 2))
        ev = np.linalg.eigvalsh(G)  # (m,k,3)
        good = (ev[:, 1:, 2] <= 18 + TOL).all(1) & (ev[:, 0, 1] <= 18 + TOL)
        nchk += len(y)
        for z in y[good]:
            out.append((int(r), int(x), int(z)))
print('raw triples', len(out), 'checked', nchk, 'time', round(time.time() - t0, 1))
np.save('words_%s.npy' % name, W.reshape(n, 27).astype(np.int8))
np.save('raw_%s.npy' % name, np.array(out, dtype=np.int32))
