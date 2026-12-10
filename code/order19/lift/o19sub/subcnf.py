"""Full k-row lift CNF (all pairs linked): rows R of K, R1 for every row, R2 + column disjointness for EVERY pair.
This is the complete local condition of a row sub-configuration (no other rows).  Independent of cf.c.
"""
import itertools
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
p = 19; X = range(1, p)


def cnf_full(K, R, links=None, dlinks=None, rlinks=None):
    M = len(K[0])
    pool = IDPool(); cl = []
    V = lambda x, a, j: pool.id(('P', x, a, j))
    def eq(lits, n): cl.extend(CardEnc.equals(lits=lits, bound=n, vpool=pool, encoding=EncType.seqcounter).clauses)
    if links is None: links = list(itertools.combinations(R, 2))
    if dlinks is None: dlinks = links
    if rlinks is None: rlinks = links
    for a in R:
        for x in X: eq([V(x, a, j) for j in range(M) if K[a][j]], 1)
        for j in range(M):
            if K[a][j]: eq([V(x, a, j) for x in X], K[a][j])
    for x in X:
        for j in range(M):
            for a, b in dlinks:
                if K[a][j] and K[b][j]: cl.append([-V(x, a, j), -V(x, b, j)])
    for a, b in [(a, a) for a in R] + rlinks:
        for d in (range(1, (p - 1) // 2 + 1) if a == b else X):
            W = []
            for x in X:
                y = (x + d) % p
                if y == 0: continue
                for j in range(M):
                    if K[a][j] and K[b][j] and (a != b or K[a][j] >= 2):
                        w = pool.id(('W', a, b, d, x, j)); W.append(w)
                        cl += [[-w, V(x, a, j)], [-w, V(y, b, j)], [w, -V(x, a, j), -V(y, b, j)]]
            eq(W, 1)
    return cl, V, pool


def colsym_clauses(K, R, V, onlycols=None):
    """[proved] columns with the same K column vector over the rows R are interchangeable in the sub-configuration problem:
    order consecutive columns of such a group by the label of the first row a* with value 1 (labels in a row are distinct)."""
    M = len(K[0]); grp = {}
    for j in range(M):
        v = tuple(K[a][j] for a in R)
        if any(v) and (onlycols is None or j in onlycols): grp.setdefault(v, []).append(j)
    cl = []
    for v, js in grp.items():
        if len(js) < 2: continue
        ast = [a for a, val in zip(R, v) if val == 1]
        if not ast: continue
        a = ast[0]
        for j, j2 in zip(js, js[1:]):
            for x in X:
                for y in X:
                    if y < x: cl.append([-V(x, a, j), -V(y, a, j2)])
    return cl
