# The rank of K modulo 3 (order 19): Lemma cong, Lemma proj, Theorem rK

Admissible K: 17x17, entries >= 0, K K^T = K^T K = 18(I+J), no row or column 2^9 0^8. Classes up to row permutations,
column permutations and transposition. r = rank of K mod 3; K mod 3 = X Phi^T, the rows of Phi are the column points.

## Files

| File | What |
|---|---|
| `gen7.c` | Stage 1 (Lemma proj): null multisets of N points of PG(R-1,3) up to PGL(R,3), R <= 7, by projection from a point of maximal multiplicity; canonical form and stabilizer order. Modes `gen7 c ...` (canonical form) and `gen7 a ...` (automorphisms, for `P6_AUT`). |
| `gen.c` | Earlier version of `gen7.c` (R <= 5, identical output), used by `analyze5.py`. |
| `stage1.py` | Resumable parallel driver for `gen7` (builds `cls_R{R}_N{N}.txt`). |
| `fourier.c`, `histform.py`, `hist_R1..7.txt`, `fcount.py`, `check1.py` | Independent count of null multisets (character sum + Moebius inversion) and the comparison with the stage-1 tables. |
| `p1.c`, `count.c`, `pg.h`, `p1_17.txt` | The first stage-1 program for R = 4 (different normalization) and a dynamic-programming count; `p1_17.txt` = its 523 classes. |
| `p6.c` | Stage 2 for R <= 7: column class x signs -> integer rows -> 17-cliques with inner product 18. Env: `P6_NOA=1` (no two rows/columns of K mod 3 with sum 0), `P6_AUT=file` (divide signs by automorphisms), `P6_ORD=1` (vertex order). |
| `p3.c`, `p5.c` | Earlier versions of stage 2 (R = 4; R <= 5 with the branching rule). |
| `drive3.py`, `drive5.py`, `drive6.py` | Resumable drivers (one process per class, record in `<tag>_done.txt`). |
| `classify.py`, `analyze5.py`, `analyze6.py`, `common.py`, `pts.py` | Classes by graph isomorphism (networkx VF2), rank, (2^9), small kernel words (type A = two rows/columns of K mod 3 with sum 0), mod-2 weight enumerator, transpose consistency, comparison with lower-rank lists and with earlier matrices. |
| `conglemma.py` | Lemma cong on the matrices of earlier searches. |
| `known/` | Matrices K from earlier searches (positive controls). |
| `K_r4_all.txt`, `K_r5_all.txt`, `K_r5_open.txt`, `K_r7_partial.txt` | The 4 classes with r = 4, the 237 with r = 5, the 107 remaining with r = 5, and the 20 classes with r = 7 found so far. The 13,650 classes with r = 6 (4 MB) are not included; they are regenerated as below. |
| `_prio.py` | Sets BelowNormal priority on Windows (no effect elsewhere). |

Requirements: gcc, Python 3 with numpy and networkx.

## Build

```
gcc -O2 -o gen7.exe gen7.c ; gcc -O2 -o gen.exe gen.c ; gcc -O2 -o p6.exe p6.c
gcc -O2 -o p5.exe p5.c ; gcc -O2 -o p3.exe p3.c ; gcc -O2 -o p1.exe p1.c ; gcc -O2 -o count.exe count.c ; gcc -O2 -o fourier.exe fourier.c
```

## Stage 1

```
for N in $(seq 1 17); do ./gen7.exe 1 $N cls_R1_N$N.txt; done
python stage1.py 2 1 17 8 ; python stage1.py 3 1 17 8 ; python stage1.py 4 1 17 8     # seconds
python stage1.py 5 1 17 8 ; python stage1.py 6 12 17 8 ; python stage1.py 7 17 17 8   # minutes to hours
python check1.py                                                                       # ALL OK
```

Expected (N = 17): 0, 3, 54, 523, 1981, 1504, 249 classes for R = 1..7, and `check1.py` prints `OK` for every table, e.g.
`cls_R4_N17.txt classes 523 orbitsum 1693317600 S 1693317600 OK`. The orbit sums for R = 5, 6, 7 are
145,079,046,115,641, 12,969,277,113,971,538,360 and 596,871,895,440,841,425,851,589.
(`python histform.py R` regenerates `hist_R{R}.txt`; for R <= 5 it agrees with `fourier.c`.)

## Stage 2

The class files are the stage-1 tables without the final `# done` line, e.g. `grep -v '^#' cls_R4_N17.txt > cls4.txt`.
`p6 R classfile FROM TO out.txt ALLOW29 MAXMULT` prints one line per class (`signings`, `cliques`, ...) and writes the matrices.

```
./p6.exe 2 cls2.txt 0 3 o2.txt 1 9          # 0 matrices
./p6.exe 3 cls3.txt 0 54 o3.txt 1 9         # 0 matrices          -> r >= 4
./p6.exe 4 cls4.txt 0 523 o4.txt 1 9        # 89,787 signings, 1060 matrices (minutes)
python classify.py o4.txt k4.json           # 4 classes, one with type A words ('A') on both sides
cp cls5.txt cls5_sorted.txt
python drive5.py 5 cls5_sorted.txt r5 0 7 14   # R = 5 (p5.exe): 265,702 signings, 20,286 matrices, about 7 CPU hours
python analyze5.py r5                        # 241 classes = 237 of rank 5 + 4 of rank 4; 130 of the 237 with type A
./gen7.exe a 6 cls6.txt aut6.txt
P6_ORD=1 P6_NOA=1 P6_AUT=aut6.txt P6_EXE=./p6.exe python drive6.py 6 cls6.txt n6 0 7 14   # about 120 thread hours
python analyze6.py n6 6 cls6.txt            # 13,650 classes of rank 6 (+195 of rank 5, 3 of rank 4), mod 2 condition holds for all
./gen7.exe a 7 cls7.txt aut7.txt
P6_ORD=1 P6_NOA=1 P6_AUT=aut7.txt P6_EXE=./p6.exe python drive6.py 7 cls7.txt r7 0 7 14   # 300-400 thread hours, not completed
```

Expected for R = 6: 27,224 orbits of signings, 148,049 matrices. The R = 4 line was re-run from this directory on
9 December 2026 and gave the numbers stated. In the original runs R = 4 was done with `p3.c` (`drive3.py`) and R = 5 with
`p5.c` (`drive5.py`, `analyze5.py`); `p6.c` reproduces their output.

## Checks (see the paper)

- Stage 1: `check1.py` (independent count) for all tables; for R = 4 also `count.c` and the class list `p1_17.txt` of `p1.c`.
- Stage 2 (one program in three versions; no independent second implementation): equal output of the versions for R = 4;
  with and without branching rule / NOA / AUT / ORD on samples; lower-rank matrices found for R = 5, 6 lie in the lower-rank
  lists; transpose consistency (printed by `analyze5.py` / `analyze6.py`); the matrices in `known/` are found again.
