# C15 with t fixing exactly one point (order 5)

Checks Theorem `c15C` of the paper (Lemma `c15Clab`, Proposition `o5crit1`). `sigma` has order 5, `t` has order 3, commutes with `sigma` and fixes exactly one point `P0` and one line `l0` (both in the fixed subplane `pi0`). As in the elation case (`../c15B`), `t` has 9 cycles of length 3 on the 27 free-point orbits (rows) and on the 27 exterior-line orbits (columns), `B[(i,a),(j,b)] = c_ij(b-a)`, and `B mod 3` splits into the layers `Bbar`, `B1`, `B2` over `F3[C3]`. Lemma `c15Clab`: with labels normalized along the t-cycles, `18I + 15J - Bbar^T Bbar = J + sum_k Gram(b_k)` where `b_k(j)` counts the labels of the three words of the t-cycle `j` on the coordinate cycle `k` (`k = 1..4`), and `sum_j b_k(j) = (9,9,9)`; the same on the dual side. In the code this is called (OQ); `3T+O` is the code of a block with `T` values 2 and `O` values 1.

The folders keep the names of the working directories, because the scripts import each other by relative paths (`../c15K` etc.). Run every command from the folder of the script. Requires Python 3 with numpy, sympy, mpmath, networkx, and gcc (WinLibs on Windows; the `.exe`/`.dll` are not in the repository). The scripts set BelowNormal priority on Windows and use one thread.

## Steps

**(1) Layer 1, two independent implementations (87 classes).**

Implementation 1 (`c15Q`, `c15K`): breadth-first search over the rows of `Bbar` with an exact canonical form, (OQ) on the row side as a monotone partial condition, then depth-first search in C, final (OQ) on both sides and classes by `c15K/canon9.py`.

    cd c15Q
    TL=540 python bfs6.py               # Python BFS to depth 5 (bfs6_lev*.pkl, resumable chunks; repeat until bfs6_lev5.pkl exists, about 25 min)
    python cq/export.py                 # tables for the C program -> cq/tables.txt
    gcc -O2 -o cq/oqbfs.exe cq/oqbfs.c
    ./cq/oqbfs.exe bfs 5                # same BFS in C (depth counts 7/39/734/17971/153101 as bfs6.py) -> cq/c_lev5.txt
    bash cq/run_dfs.sh                  # DFS to depth 9 in chunks (repeat until ALLDONE) -> cq/run/leaves_*.txt
    python final1.py                    # (OQ) both sides with oq.py (Python, independent of the C solver), classes -> final1_surv.npy (87)

Implementation 2 (`c15QV`, written independently): depth-first search with lexicographic symmetry breaking, (OQ) by its own backtracking, classes by graph isomorphism (networkx), and comparison with implementation 1.

    cd c15QV
    python export.py; gcc -O2 -o dfs.exe dfs.c
    bash run.sh                         # 189 chunks, repeat until all run/done_* exist
    python final.py                     # 87 classes; common with ../c15Q/final1_surv.npy: 87, only in one: 0

`data/Bbar87.npy` is `c15Q/final1_surv.npy` (87 matrices 9x9 in the code `3T+O`).

**(2) Layers 2 and 3 (one program, Python and a C port).** `c15Q/lift2.py` (Python, used for 79 classes) and `c15heavy/l3c.c` (C port of the same procedure, used for the classes 41, 44, 46, 51, 75, 79 and 80; it agrees with the Python version in all counts and in the surviving matrices on the classes 0, 12, 15, 17; `cmpkeep.py`).

    cd c15Q; mkdir -p cq/l3; bash cq/run_l3.sh           # Python: cq/l3/res_<k>.json, res_<k>.npy (matrices passing A >= 0)
    cd c15heavy; gcc -O2 -o l3c.exe l3c.c
    python export.py 41 44 46 51 75 79 80               # job_<k>.txt
    mkdir -p run; bash run_one.sh 51                    # per class (resumable): res_<k>.json, res_<k>.npy
    python dedup.py 51                                  # uniq_<k>.npy

Expected: classes 46 and 60 (transposes) give 0 matrices; 41: 24156, 44: 20736 (80: the transposes), 51: 39924, 75: 39492, 79: 18864; the other 79 classes give 44 matrices in total (`data/c15Q_psd44.npy`, class and index in `data/c15Q_psd44_index.txt`). Class 60 was not lifted (transpose of 46). In total 143216 matrices `B`.

**(3) Stage 4, two independent implementations.**

Implementation 1 (`c15heavy/s4det.py`, `mkalive.py`, `crith.py`; `c15Q/final2.py`, `crit_one.py` for the 44): `det A` (Bareiss), Lemma `o5H4`, `9 | i`, `c2 <= 195`, and Proposition `o5Q` through the t-decomposition of `A` (a norm condition from Q(omega) on `Delta3 = det(sum_b A[(i,0),(j,b)] omega^b)`), then Proposition `o5crit` (floating-point prefilter over the 9-sets, exact `Fraction` check, clique search). Singular `A` (8 matrices from step 2, all of corank 1): `o5det0/step3.py` (signed cliques, Proposition `o5crit1`).

    cd c15heavy; bash run_s4.sh 41 44 79 51 75          # s4_<k>.jsonl -> alive_<k>.json -> crit_<k>.jsonl
    cd c15Q; python final2.py; python crit_one.py 0      # the 44 matrices of the 79 classes
    cd o5det0; python step3.py; python ctrl.py

Implementation 2 (`c15verify`, written independently, exact integer arithmetic): Proposition `o5Q` by Hasse invariants from the leading principal minors of `A` (own Hilbert symbols; certificate = side and prime `p` with `eps_p(A) = -1`), Proposition `o5crit` with all 4686825 9-sets filtered modulo two primes (no false negatives) and checked exactly with the integer adjugate, and Proposition `o5crit1` (corank 1) with `(A + kk^T)^{-1}`; own clique search (branch and bound with greedy colouring).

    cd c15verify; gcc -O2 -shared -o enum9.dll enum9.c
    python ctrl.py 8 8                  # positive controls -> ctrl.json
    python run_c15q.py                  # the 10 survivors of the 44 (2 nonsingular, 8 of corank 1) -> c15q.json
    python qcheck_c15q.py               # (Q) on the 44, comparison with the first program
    python run_alive.py 41 570          # per class, resumable, 570 s per run; repeat until "done" (also 44 79 51 75)
    python qcheck.py 41 570             # certificates for the matrices not passing (Q) (also 44 79 51 75)
    python compare.py                   # per matrix and side: 9-sets, partitions, max clique vs crit_<k>.jsonl

Expected (13 is needed for a plane):

| | count / result |
|---|---|
| layer-1 classes (both implementations) | 87 |
| matrices `B` after layers 2, 3 and `A >= 0` (both sides) | 143216 (from 19 classes) |
| `A` singular (corank 1 on both sides) | 8 |
| nonsingular, excluded by Proposition `o5Q` | 106954 (implementation 2: a prime `p` with `eps_p(A) = -1` for each) |
| nonsingular, passing `o5Q` | 36254 (41: 3456, 44: 5112, 79: 4536, 51: 12420, 75: 10728, others: 2) |
| max clique, Proposition `o5crit` (both sides) | at most 4 |
| max signed clique, Proposition `o5crit1` (8 singular, both sides) | at most 1 |

Lemma `o5H4`, `9 | i` and `c2 <= 195` hold for every nonsingular matrix and exclude nothing. For every matrix passing `o5Q` and both sides, the numbers of 9-sets with `1_S^T A^{-1} 1_S = 9/13`, of partitions and the maximal clique agree between the two implementations. For the 8 singular matrices the partitions, signed vertices and cliques agree; implementation 1 lists fewer sets with `d_S = 0` (its floating-point pseudo-inverse filter loses some of them), which does not change the partitions. Positive controls (`c15verify/ctrl.py`): random words with (F1) and (F4) (nonsingular `A`): the 13 true partitions are found as the maximal clique; words of corank 1 obtained from `../conjQ/Q_counterexample.txt` by label exchanges keeping (F1) and (F4): signed clique of size 13; random words with (F1) without (F4): clique 13 only when (F4) is dropped.
