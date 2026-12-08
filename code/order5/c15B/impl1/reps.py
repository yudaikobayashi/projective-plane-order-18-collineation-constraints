# Classes of the layer-1 content matrices under row x column permutations (exact canonical form canon9).
# Input: bfs4_B_18.0.npy (from bfs4.py B); output: B_reps.npy (one representative per class, code 3T+O per block).
import numpy as np
from canon9 import canon9
A = np.load('bfs4_B_18.0.npy')
reps = {}
for TY in A:
    reps.setdefault(canon9(TY), TY)
print('content matrices', len(A), 'classes', len(reps))
np.save('B_reps.npy', np.array(list(reps.values())))
