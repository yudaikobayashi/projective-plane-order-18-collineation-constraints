import pickle, sys, numpy as np, time
from vcrit import criterion
S = pickle.load(open('surv4.pkl', 'rb'))
log = open('vcrit.log', 'a')
which = [int(x) for x in sys.argv[1].split(',')]
for k in which:
    B = S[k].astype(np.int64)
    for side, A in (('t', 18 * np.eye(27, dtype=np.int64) + 5 - B.T @ B), ('d', 18 * np.eye(27, dtype=np.int64) + 5 - B @ B.T)):
        r = criterion(A)
        if r['det'] == 0:
            print(f'surv {k} side {side}: det A = 0', file=log, flush=True); continue
        d = int(r['det'])
        print(f'surv {k} side {side}: det A = {d} (= 2^{(d & -d).bit_length()-1} * ...), cond {r["cond"]:.1f}, '
              f'float cand {r["cand"]}, exact 9/13 sets {r["good"]}, partitions {r["parts"]}, edges {r["edges"]} '
              f'(without F4 {r["edges_noF4"]}), max clique {r["maxclique"]}  {r["time"]:.1f}s', file=log, flush=True)
