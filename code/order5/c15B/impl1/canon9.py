# exact canonical form of a 9x9 type matrix under row x column permutations (min over row perms of sorted column codes)
import itertools, numpy as np
P=np.array(list(itertools.permutations(range(9))),dtype=np.int8)
W=(7**np.arange(9)[::-1]).astype(np.int64)
def canon9(TY):
    best=None
    for s in range(0,len(P),40320):
        Pp=P[s:s+40320]
        codes=(TY[Pp].astype(np.int64)*W[None,:,None]).sum(1); codes.sort(1)
        c=codes[np.lexsort(codes.T[::-1])[0]]
        if best is None or tuple(c)<best: best=tuple(c)
    return best
