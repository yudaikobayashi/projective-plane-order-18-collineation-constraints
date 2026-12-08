# Symmetric families of B (order 5)

Checks Theorem `o5symB` of the paper. Gamma (order 9, `Z9` or `Z3^2`) acts semiregularly with orbits 9, 9, 9 on the rows and on the columns of `B`, i.e. `B[(i,g),(j,h)] = b_ij(h-g)`. A *word* is one row orbit `(b_i0, b_i1, b_i2)` (3 blocks of 9). Structural isomorphism: rows `(i,g) -> (s i, a(g)+d_i)`, columns `(j,h) -> (p j, a(h)+c_j)`, `a` in Aut(Gamma).

Conditions on `B`: (F3), `delta <= 5` and `A = 18I + 5J - G` positive semidefinite on both sides (`G = B^T B` and `B B^T`), `c2 <= 195`, rank `r <= 13` of `G` on `1^perp` over F3 with discriminant `1` if `r = 13` (both sides), and `det A in {0} u 3^12 * 13 * (square)` ("H4", Lemma `o5H4`). Then the clique criterion of Proposition `o5crit` (program `../criterion/impl2/bv.py`) on both sides.

Requires Python 3, numpy, networkx, python-flint (impl1), a C compiler (impl2). Run each command from its own folder. `crit.py` also needs `../../criterion/impl1/s20_B_t.npy` (run `python s20.py` in `../criterion/impl1` first); it is used only to recognize the known classes.

Implementation 1 (`impl1/`):

    python genB.py Z9;    python genB.py Z3^2     # words, B with delta <= 5 and PSD -> W_*.npy, B_*.json (about 40 s / 20 s)
    python filt.py Z9;    python filt.py Z3^2     # c2, rank and disc mod 3, H4 -> F_*.json
    python dedupe.py Z9;  python crit.py Z9       # classes (VF2), criterion -> C_Z9.json
    python inv.py Z3^2;   python iso3.py Z3^2;  python crit2.py Z3^2   # classes (structural maps), criterion -> C_Z3^2.json
    python ctrl.py                                # positive control

Implementation 2 (`impl2/`, written independently, except that it uses the criterion program `bv.py`; `filtV.py` reads the impl1 output for comparison, so run impl1 first):

    gcc -O2 -o canon canon.c                      # canon.exe on Windows
    python genV.py Z9;    python genV.py Z3       # raw triples -> words_*.npy, raw_*.npy (about 25 s each)
    python tcanon.py Z9;  python tcanon.py Z3     # invariance of the canonical form under 300 random structural maps
    python filtV.py Z9;   python filtV.py Z3      # structural orbits, conditions on B, comparison with impl1 -> surv_*.json
    python critV.py Z9;   python critV.py Z3      # criterion, both sides -> crit_*.jsonl (resumable)
    python critV.py ctrl                          # positive controls (seeds 101, 202)

Expected:

| | Z9 | Z3^2 |
|---|---|---|
| words (single-word conditions) / orbits of words | 88452 / 24 | 85536 / 8 |
| structural orbits with delta <= 5, PSD (both sides) | 4901 | 668 |
| ... and c2 <= 195 | 4901 | 668 |
| ... and r <= 13, disc (both sides) | 15 | 80 |
| ... and H4 | 13 | 80 |
| r = 13 on a side (all with disc = -1) | 33 | 48 |
| ranks `(r_t, r_d)` of the survivors | (8,8) x3, (10,10) x5, (10,12)/(12,10) x4, (12,12) x1 | (10,10) x76, (8,8) x2, (10,12)/(12,10) x2 |
| `det A = 0` | 0 | 0 |
| max clique (both sides, 13 needed) | <= 6 | <= 6 |

The impl1 entry counts (54643 / 30660 after `genB.py`, 173 / 8112 after `filt.py`) depend on its choice of representatives; `filtV.py` reduces them to the same 4901 / 668 and 13 / 80 structural orbits. impl1 finds 7 classes for Z9 (general isomorphism) and 80 for Z3^2; the 7 classes lie in the 13 orbits. The maximal clique is the same without (F4). Positive controls: the 13 columns of a random `F` with (F1) are recovered as a 13-clique.

Proposition `o5Q` (Hasse invariants, not used in the theorem) on the 7 + 80 classes, both sides, using `../criterion/hasse/qv.py`; also prints `v_3(det A)`:

    python qsym.py                                # -> data/qsym.json (about 15 s)

Expected: excluded by `o5Q` 5 of 7 (Z9) and 54 of 80 (Z3^2); the 28 remaining classes have at least 39 9-sets and 13 partitions on both sides; `v_3(det A) >= 28` everywhere.

Data (`data/`): `surv_Z9.json`, `surv_Z3.json` (the 13 and 80 surviving orbits with their invariants), `crit_*.jsonl` (criterion per orbit and side: numbers of 9-sets, partitions, edges, maximal clique), `C_Z9.json`, `C_Z3^2.json` (impl1 classes with the same data), `qsym.json` (output of `qsym.py`).
