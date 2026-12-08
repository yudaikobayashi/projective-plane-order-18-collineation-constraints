# Criterion on B for the words F (order 5)

Checks Proposition `o5crit` / Corollary `o5Bex` of the paper. For a matrix `B` with nonsingular `A = 18I + 5J - B^T B`, a word set `F` with (F1)-(F4) exists iff there are 13 pairwise compatible partitions of the 27 words into three 9-sets `S` with `1_S^T A^{-1} 1_S = 9/13` (compatible: value `1/39` for all cross pairs, and `|S & T| <= 5` for (F4)). Side `t` uses `B` (exterior-line words), side `d` uses `B^T` (dual plane).

Data (`data/`): `B_cls0..3.npy`, the four classes of group matrices over Z9:Z3 (class 3 is the one with r = 13); `z9good.json`, the 29 Z9-invariant single-cycle classes (entry 20 is the one with r = 10).

Requires Python 3, numpy, networkx. Each run takes a few seconds.

Implementation 1 (`impl1/`, floating-point filter, then exact `Fraction`; `verify2.py` is a second program working modulo two primes, no shared code):

    cd impl1
    python cand.py cls0t cls0d cls1t cls1d cls2t cls2d cls3t cls3d   # candidate 9-sets, writes cand_*.npy
    python clique.py cls0t cls0d cls1t cls1d cls2t cls2d cls3t cls3d # partitions, edges, max clique ("-cls2t" drops (F4))
    python verify2.py cls0t cls0d cls1t cls1d cls2t cls2d
    python s20.py                                                    # entry 20 of z9good.json, writes s20_B_*.npy
    python mkF.py 1; python cand.py ctrlF1.npy; python clique.py -ctrlF1  # positive control (random F, no (F4))

Implementation 2 (`impl2/`, written independently: meet-in-the-middle over the 9-sets, congruence on adj(A) modulo 2^64 plus float filter, then exact integers; own branch and bound, cross-checked with networkx):

    cd impl2
    python runB.py 0 1 2 3
    python s20v.py      # rebuilds all 29 single-cycle B, ranks, then entry 20
    python ctrl.py      # positive controls (seeds 11-13); last lines compare with impl1/s20_B_t.npy (run impl1/s20.py first)

Expected (13 is needed):

| case | 9-sets with 9/13 | partitions | edges | max clique |
|---|---|---|---|---|
| class 0 t / d | 39 / 3 | 19 / 1 | 0 / 0 | 1 / 1 |
| class 1 t, d | 423 | 297 | 711 | 3 |
| class 2 t / d | 567 / 1044 | 54 / 2481 | 0 / 18231 | 1 / 6 |
| class 3 t, d | 945 | 729 | 2034 | 3 |
| entry 20 t, d | 3 | 1 | 0 | 1 |

The numbers are the same without (F4). `det A` (impl2 output) is non-zero in all cases. Positive controls: the 13 columns of the random `F` are recovered as a 13-clique and the recovered agreement matrix equals `A`.

## Rational condition (Proposition `o5Q`)

`hasse/qv.py` checks `A (+) 3(I+J)_12 ~ I_39` over Q (exact LDL^T, Hilbert symbols, Hasse invariant `c_p = prod_{i<j} (a_i,a_j)_p`); requires numpy, sympy. Run from any directory, each a few seconds:

    python hasse/qv.py K        # Gram of the basis of K is 3(I+J)_12; controls F1, F2
    python hasse/qv.py ctrl 1   # positive controls (impl1/ctrlF*.npy and random F): no failing prime
    python hasse/qv.py z9z3     # classes 0, 1 fail at {2, 3} on both sides; classes 2, 3 pass
    python hasse/qv.py s1       # all 29 entries of z9good.json fail on both sides (an even number of primes)
