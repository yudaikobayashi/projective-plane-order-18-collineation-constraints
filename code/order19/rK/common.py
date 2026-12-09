import os, numpy as np, itertools, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
OPEN = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'known', 'K_open_2_9free.txt')
def readK(line):
    rows = line.strip().split(',')
    return np.array([[int(c) for c in r] for r in rows], dtype=int)
def load_open():
    return [readK(l) for l in open(OPEN) if l.strip()]
def valid(K):
    n = K.shape[0]; T = 18*(np.eye(n, dtype=int)+1)
    return (K@K.T == T).all() and (K.T@K == T).all() and K.min() >= 0 and K.max() <= 4
def rank3(M):
    M = M.copy() % 3; r = 0; R, C = M.shape
    for c in range(C):
        p = None
        for i in range(r, R):
            if M[i, c]: p = i; break
        if p is None: continue
        M[[r, p]] = M[[p, r]]
        M[r] = (M[r] * M[r, c]) % 3   # inverse of 1 is 1, of 2 is 2
        for i in range(R):
            if i != r and M[i, c]: M[i] = (M[i] - M[i, c]*M[r]) % 3
        r += 1
    return r
def small_words(K, side):
    """weight<=3 words f (on columns if side=='col': K f = 0 ; on rows: f K = 0), mod 3, up to global sign."""
    M = K % 3 if side == 'col' else (K.T) % 3
    n = M.shape[1]; out = []
    for w in (2, 3):
        for S in itertools.combinations(range(n), w):
            for signs in itertools.product((1, 2), repeat=w-1):
                s = (1,) + signs
                v = sum(si*M[:, j] for si, j in zip(s, S)) % 3
                if not v.any(): out.append((S, s))
    return out
def classify(K, side, S, s):
    """Lemma A/B/C types (arc19 NOTES). side col: columns of K; row: rows."""
    M = K if side == 'col' else K.T
    if len(S) == 2:
        i, j = S
        if s[1] == 1: return 'A'   # e_i+e_j : invariant 3-arc
        return 'B'
    if s == (1, 1, 1): return 'C+'
    return 'C-'
