Computations for Lemma `lem:C19` (Theorem `thm:D19`, order 19). Points of PG(1,16) are 0..15 (GF(16) with x^4+x+1) and 16 (infinity). Two independently written implementations.

Implementation 1 (C, tdelta19):
- `pgl16.py` builds PGL(2,16) and PGammaL(2,16) (orders 4080, 16320); its first part is executed by `dump.py` and `dumpg.py` (each about 2 seconds).
- Step (i): `python dump.py` writes `der.txt` (the 6272 derangements of PGammaL(2,16), 5 PGammaL-class representatives), then `gcc -O2 -o ex ex.c && ./ex`. For each representative g it lists all sharply transitive 17-sets containing id and g (exact cover). Expected output `ex.out`: no solution for the 3 classes outside PGL, one solution (a subgroup) for each of the 2 classes of elements of order 17; under 10 seconds.
- Step (iii): `python dumpg.py` writes `pgl.txt` (PGL(2,16), 17 conjugacy-class representatives), then `gcc -O2 -o fam fam.c && ./fam` (needs 70 MB for the multiplication table). It searches pi_1 = id, pi_2 a class representative, pi_3, ..., pi_18 in PGL(2,16) with every T_delta a Singer coset not containing id. Expected output `fam.out`: `sols 0` (17,904,161 nodes); about 20 seconds.

Implementation 2 (Python, verify4, written without reading the C code):
- `grp.py` builds PGL(2,16) and PGammaL(2,16) directly (Moebius maps and Frobenius).
- Step (i): `python sharp.py` enumerates all sharply transitive 17-subsets of PGammaL(2,16) containing id. Expected output `sharp.out`: 120 solutions, all in PGL and all subgroups, equal to the 120 Singer subgroups; about 20 minutes.
- Step (iii): `python fam.py` does the search of step (iii), with pi_2 running over the 6 PGammaL-classes of non-identity elements of PGL(2,16), and checks every placed element pairwise. Expected output `fam1.out`: 0 solutions, 87,154 nodes; about 12 seconds.

No positive control was obtained for step (iii): we tried to plant a solution in which all T_delta equal one Singer group (with the `distinct` condition switched off), but the search for the required map from Z_19^* to Z_17 did not finish in 900 seconds. So the two `fam` programs are checked only against each other.
