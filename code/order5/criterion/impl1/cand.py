# Step 1: all 9-subsets S of the 27 words with 1_S^T A^{-1} 1_S = 9/13 (exact).
try:  # BelowNormal priority (Windows only)
    import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x4000)
except Exception:
    pass
# Theory: A = Y Y^T (Y = 27x39 incidence words x (coordinate,symbol)), A nonsingular
#  => Y^T A^{-1} Y = I - Pi_K, K = {column-constant, sum 0}, so every symbol class v has
#  v^T A^{-1} v = 9/13, two classes of different coordinates 1/39, same coordinate -4/13.
import sys, itertools, numpy as np
from fractions import Fraction as Fr

def Amat(B):
    G = B.T @ B
    return 18*np.eye(27, dtype=np.int64) + 5 - G

def exact_inv(A):
    n = len(A); M = [[Fr(int(A[i][j])) for j in range(n)] + [Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
        iv = 1 / M[c][c]; M[c] = [x * iv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]; M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [row[n:] for row in M]

def candidates(A, tol=1e-6):
    Ai = np.linalg.inv(A.astype(float))
    out = []
    combos = itertools.combinations(range(27), 9)
    while True:
        chunk = np.fromiter(itertools.islice(combos, 400000), dtype=np.dtype((np.int8, 9)))
        if len(chunk) == 0: break
        q = np.zeros(len(chunk))
        for i in range(9):
            for j in range(9):
                q += Ai[chunk[:, i], chunk[:, j]]
        out.append(chunk[np.abs(q - 9/13) < tol])
    C = np.concatenate(out)
    Ae = exact_inv(A)
    keep = []
    for S in C:
        v = sum(Ae[i][j] for i in S for j in S)
        if v == Fr(9, 13): keep.append(S)
    masks = np.array([sum(1 << int(i) for i in S) for S in keep], dtype=np.int64)
    return masks, Ae, len(C)

if __name__ == "__main__":
    import time
    for tag in sys.argv[1:]:
        t0 = time.time()
        if tag.startswith('cls'):
            i, side = int(tag[3]), tag[4]
            B = np.load(f'../data/B_cls{i}.npy')
            if side == 'd': B = B.T
            A = Amat(B)
        else:
            F = np.load(tag); A = (F[:, None, :] == F[None, :, :]).sum(2)
        masks, Ae, nf = candidates(A)
        np.save(f'cand_{tag.replace("/", "_").replace(".npy","")}.npy', masks)
        print(tag, 'float', nf, 'exact', len(masks), f'{time.time()-t0:.0f}s', flush=True)
