# Check the identity behind certificate56.txt with the independent equations of ../split_mw/split_mw.py:
# under H(56),  12 B(0,0,12) + 13 B(13,1,10) + 2 B(12,1,11) + 2 B(0,1,15) = -1053
# (B(t) = number of sigma-invariant words of type t = (|S cap pi0|, inf-bit, #orbits); weights 60, 64, 68, 76).
# The identity is implied by the linear system iff appending it does not raise the rank of [A|b].
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "split_mw"))
import split_mw as S
from flint import fmpz_mat

rows = S.build(56)
base = fmpz_mat(rows).rank()
def with_row(rhs):
    r = [0] * (S.nT + 1)
    for t, c in [((0, 0, 12), 12), ((13, 1, 10), 13), ((12, 1, 11), 2), ((0, 1, 15), 2)]:
        r[S.idx[t]] = c
    r[-1] = rhs
    return fmpz_mat(rows + [r]).rank()
print("rank [A|b] =", base, "; with identity (rhs -1053):", with_row(-1053), "; control (rhs 0):", with_row(0))
assert with_row(-1053) == base and with_row(0) == base + 1
print("identity implied by H(56); since all four counts are >= 0, H(56) is impossible")
