# C15 with an elation (order 5)

Checks Theorem `c15E` of the paper (Lemmas `c15Eblk`, `c15Em3`). `sigma` has order 5, `t` is an elation of order 3 commuting with `sigma`. `t` has 9 cycles of length 3 on the 27 free-point orbits (rows) and on the 27 exterior-line orbits (columns), so `B[(i,a),(j,b)] = c_ij(b-a)` (9x9 array of circulant 3x3 blocks). Lemma `c15Eblk` gives `delta(E,tE)` in {1,2,4} on both sides, hence each block column and block row distributes `2,2,1,1` as `{2,2}{1}{1}`, `{2,1}{2,1}`, `{2,1}{2}{1}` or `{1,1}{2}{2}`.

Steps: (1) layer 1: content matrices `(T,O)` (`T`, `O` = numbers of 2s and 1s per block, `Bbar = 2T+O`) up to row x column permutations, with `Bbar^T Bbar <= 18` and `Bbar Bbar^T <= 18` on `1^perp` and `m3 = rank_F3(Bbar^T Bbar on 1^perp) <= 4` on both sides; (2) lifts to 27x27 `B` with `delta <= 5`, `A = 18I + 5J - B^T B >= 0`, `r <= 13` and `disc = 1` if `r = 13` (Proposition `o5mod3`), both sides; (3) the criterion of Proposition `o5crit` on both sides.

Requires Python 3, numpy, networkx, a C compiler (impl2). Run each command from its own folder.

Implementation 1 (`impl1/`; layers of `B mod 3` over `F3[C3]`; criterion with `../criterion/impl1`):

    python bfs4.py B              # layer 1, exact canonical form -> bfs4_B_18.0.npy (70 matrices, about 15 s)
    python reps.py                # classes -> B_reps.npy (18)
    python lift.py B_reps.npy     # layers 2 and 3 -> B_reps_lift.npy (4 matrices, about 3 min)
    python crit.py                # Proposition o5crit, both sides of each survivor (about 2 min)
    python l2lin.py B_reps.npy    # optional: layer 2 as linear equations (agrees with lift.py)

Implementation 2 (`impl2/`, written independently; `l1final.py`, `cmp_reps.py`, `cmp_lift.py` read the impl1 output only for comparison, so run impl1 first):

    gcc -O2 -o rank3 rank3.c      # rank3.exe on Windows
    python l1enum.py l1           # layer 1, VF2 classes -> l1.pkl (about 15 s); M3PRUNE=0 disables the partial m3 bound
    python l1final.py             # final layer-1 conditions -> l1_keep.pkl (18)
    python cmp_reps.py            # bijection with impl1/B_reps.npy
    python l1lift3.py 600         # lift of all 18 classes (time limit 600 s per class; about 7 min in total)
    python cmp_lift.py            # survivors -> surv4.pkl, bijection with impl1/B_reps_lift.npy
    python run_crit.py 0,1,2,3    # own exact criterion, both sides -> vcrit.log
    python ctrl_z9.py             # survivors vs the Z9:Z3 group matrices ../criterion/data/B_cls*.npy

Expected:

| | count |
|---|---|
| layer-1 classes (18 both implementations) | 18 |
| lifts with delta <= 5, PSD, r <= 13, disc (both sides) | 4 (all from one layer-1 class) |
| classes of the 4 under row x column permutations | 2: `B_cls2` and its transpose |
| `(r, disc)` side t / side d | (12, 1) / (10, -1), or swapped |
| criterion, the two sides | 567 / 1044 9-sets, 54 / 2481 partitions, 0 / 18231 edges, max clique 1 / 6 (13 needed) |

`det A != 0` on both sides (499514946268413074688). In impl2, `A >= 0` alone keeps up to about `5*10^5` gauge-fixed lifts per class; `r <= 13` with the discriminant leaves the 4. Controls: `M3PRUNE=0 python l1enum.py l1nom3` then `python ctrl_l1.py l1nom3.pkl` (after `l1final.py`) gives 149 complete classes, which the final layer-1 conditions reduce to the same 18; `ctrl_z9.py` finds two survivors isomorphic to `B_cls2` and two to its transpose. The clique programs recover a 13-clique for random words with (F1) (see `../criterion`).

Data (`data/`): `B_reps.npy` (the 18 layer-1 classes, block code `3T+O`), `B_survivors.npy` (the 4 matrices `B`).
