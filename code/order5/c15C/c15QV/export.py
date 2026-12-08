# export tables for dfs.c: rows (sorted descending lex), label vectors of the norms that occur
import numpy as np
from common import *
R = rows_np(); order = np.lexsort(R.T[::-1])[::-1]; R = R[order]
np.save('rows_sorted.npy', R)
L = np.concatenate([C4[C4norm == n] for n in (12,14,18,20,22)])
with open('tables.txt','w') as f:
    f.write('%d\n' % len(R))
    for r in R: f.write(' '.join(map(str, r)) + '\n')
    f.write('%d\n' % len(L))
    for v in L: f.write(' '.join(map(str, v)) + '\n')
print(len(R), len(L))
