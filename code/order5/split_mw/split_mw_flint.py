# Same equations as split_mw.py; exact rank over Z (= rank over Q) via python-flint fmpz_mat.
import sys
import split_mw as S
from flint import fmpz_mat, nmod_mat

def status(W):
    rows = S.build(W)
    A = fmpz_mat([r[:-1] for r in rows]); Ab = fmpz_mat(rows)
    ra, rab = A.rank(), Ab.rank()
    p = 2**61 - 1  # cross-check mod p
    rp = nmod_mat([[x % p for x in r] for r in rows], p).rank()
    return ra, rab, rp

if __name__ == "__main__":
    S.golay_check()
    print("span types:", sorted(((S.wt(t), t, c) for t, c in S.span.items())))
    print("types", S.nT, flush=True)
    for W in [None] + [int(x) for x in sys.argv[1:]]:
        ra, rab, rp = status(W)
        print(f"W={W}: rank A={ra}, rank [A|b]={rab}, rank_p [A|b]={rp}, free={S.nT-ra}, {'INCONSISTENT' if rab > ra else 'consistent'}", flush=True)
