# The collineation group of a projective plane of order 18

> **Status.** Draft preprint, **not peer reviewed**. We did not find the main result in the literature we searched. Known: the lemma that a group of (Q, L)-elations of order n/2 gives a Hadamard matrix is the case n ≡ 2 (mod 4) of an argument of Suetake (*RIMS Kôkyûroku* 1109 (1999), 90–100, Theorem 2.7, read; *J. Combin. Theory Ser. A* 93 (2001), 93–111, Theorem 2.8, read in part), who treats n ≡ 0 (mod 4); the parity condition for elements of prime order is a theorem of Lander (*J. London Math. Soc. (2)* 24 (1981), 193–204, abstract only; also *Symmetric Designs: An Algebraic Approach*, 1983, Theorem 3.20(2), read).
> Most derivations and all programs were done by AI (Claude, Anthropic) under the author's direction; the author set the problem, directed the research and judged the results.

**Main result.** If a projective plane Π of order 18 exists, then Aut Π is one of the following:

- a 3-group of order at most 3^3 and exponent at most 9;
- C5;
- C7, or C7 ⋊ C3 (whose elements of order 3 fix exactly one point);
- C19.

In particular every collineation has order 1, 3, 5, 7, 9 or 19.

The computer-assisted steps are: no collineation of order 17 ([projective-plane-order-18-no-collineation-17](https://github.com/yudaikobayashi/projective-plane-order-18-no-collineation-17)); no collineation group of order 49, no group 19 ⋊ 3, the fixed structure in 7 ⋊ 3, the group C5 × C3², the group C15 (code in `code/order5/c15B`, `code/order5/c15C`), an enumeration of admissible permutation groups (used for the bound 3^3), and no collineation of order 27. Each was done with at least two independently written programs (for C15 with one exception: the lifting of the top layer, one program in Python and a C port); code and data are in [projective-plane-order-18-small-words](https://github.com/yudaikobayashi/projective-plane-order-18-small-words). Everything else is by hand.

**Open cases.** Single collineations of order 5, 7 and 19; C7 ⋊ C3 (one type); three types of elements of order 9.

- Paper: [`paper/main.pdf`](paper/main.pdf) (source `paper/main.tex`)

## History

- **2026-12-10.** Partial results (not changing the main theorem). Order 19: partial lifts of the orbit matrix K on a few rows; a 4-row submatrix Q that does not lift (Theorem Q19; both stages by two independent programs, the last stage by four). It excludes all three matrices K with rank 4 modulo 3 (so the rank is at least 5), 5 of the 107 with rank 5, 12 of the 13,650 with rank 6 and 4 of the 20 known with rank 7. Further 4-row submatrices (Proposition S19; first stage by one program, second stage by two) exclude 11 more with rank 5, 22 with rank 6 and 2 with rank 7; a second argument for one matrix of rank 4 (Lemma PT19). Order 3, elations: at most 28 invariant subplanes of order 3 pass through three points of the axis, so no "closed triple" (Theorem o3:closed; integer Farkas certificates, checked by two programs). Code in `code/order19/lift` and `code/order3/closedtri`.
- **2026-12-09.** No collineation group C15 (Theorem c15C, with Theorem c15E for the elation case), so Aut Π ≅ C5 when 5 divides its order. For the element t of order 3 fixing one point: an identity for the top layer of the orbit matrix (Lemma c15Clab), enumeration of that layer (87 classes, two programs), lifting of the other layers with the mod-3 rank and A ⪰ 0 (143216 matrices), then the rational condition and the A⁻¹ clique criterion, with a corank-1 version for 8 singular cases (Proposition o5crit1); this last stage by two independent programs. Code in `code/order5/c15C`.
- **2026-12-08.** New section on collineations of order 3 (not changing the main theorem): the five possible fixed structures; all open cases except orders 5, 7, 19 and groups of order 27 of exponent 3 reduce to elations and to collineations fixing only a flag; for elations, the invariant subplanes PG(2,3) correspond to the J's of a symmetric transversal design STD_3[18;6], at most 1512 of them and never "completely sub" (unlike PG(2,9), PG(2,27)); for the flag type, a triangle lemma and the block structure of the orbit matrix.
- **2026-12-08.** Partial results (not changing the main theorem): for order 19, the binary code of the orbit matrix is unique up to equivalence (dimension 8, weight enumerator 1 + 17y^4 + 187y^8 + 51y^12, automorphism group of order 322560), by hand from the absence of invariant hyperovals; for order 5, no reduced invariant code word of weight 28 outside the span of the lines of the fixed subplane (by hand); an elementary second proof of the lemma on groups of order 343 (no characters).
- **2026-12-07.** Collineations of order 5 (Section 9.3, not changing the main theorem): the extended binary code must contain a σ-invariant word of weight at most 56 outside the span of the lines of the fixed subplane (exact linear algebra plus an exact Farkas certificate, two programs; weight 60 from linear algebra alone); a reduced form of such words and a parity condition linking them to the 27 ternary words; a remark that the pairwise conditions c4 ≤ 2, c5 ≥ 14 alone do not suffice (explicit set of 27 words). Code in `code/order5/word56`, `split_mw`, `conjQ`.
- **2026-12-07.** New last section "Limits of arithmetic methods" (not changing the main theorem): the rational (Hasse–Minkowski/Hughes) conditions and the character-level equations are satisfied for collineations of order 5, 7 and 19; no invariant subplane for order 19; no integral solution invariant under a regular group of order 343; invariant odd-type sets for order 7 have at least 35 points; known planes of other orders ("twins") sharing the arithmetic data of each case; and a reformulation of order 19 as 18 permutations of 17 symbols (a frequency-hopping family meeting the Peng–Fan bound with equality), with a remark on a multiplier conjecture.
- **2026-12-07.** New final section with partial results on the open cases (not changing the main theorem): a 3-group with a central element of subplane type has exponent 3; two configurations of groups of order 27 excluded by hand; no hyperoval invariant under a collineation of order 19 (computer, two programs), with consequences for its orbit matrix and binary code, and a lemma on the rank of the orbit matrix mod 3; a reduction of collineations of order 5 to a set of 27 ternary words of length 13, whose order-12 analogue is shown not to exist (SAT, DRAT-checked). Code for these is in `code/`.
- **2026-12-06.** Every 3-subgroup of Aut Π has order at most 27 (Theorem s33). The new ingredient is a counting argument modulo 4 for groups of order 27 fixing a flag; the proof is by hand except for one step that uses the existing enumeration of admissible groups.
- **2026-12-05.** Rewritten as a paper on the whole collineation group (title changed from "The order of the collineation group of a projective plane of order 18"). New: every 3-subgroup has order at most 3^4 and exponent at most 9; no collineation of order 27; Aut Π is C5 or C15 when 5 divides its order.
- **2026-12-05.** No abelian collineation group of order 81; C5 × P and 7 ⋊ 3 described.
- **2026-12-04.** 19 ⋊ 3 and groups of order 49 excluded (computer-assisted).
- **2026-12-03.** Groups of order 343 of exponent 7 excluded.
- Earlier versions proved |Aut Π| = 3^a · m with m ∈ {1, 5, 7, 19, 49, 343}; that proof is Section 3 of the current paper. Earlier versions are in the git history.

## Related papers on the projective plane of order 18

Each repository holds one paper.

Ideas that were tried for order 18 and did not work are recorded, with the reasons, in [`approaches-that-did-not-work/`](approaches-that-did-not-work/).

- [projective-plane-order-18-no-collineation-17](https://github.com/yudaikobayashi/projective-plane-order-18-no-collineation-17): no collineation of order 17 (computer-assisted).
- [projective-plane-order-18-collineation-constraints](https://github.com/yudaikobayashi/projective-plane-order-18-collineation-constraints): the structure of the full collineation group.
- [projective-plane-order-18-small-words](https://github.com/yudaikobayashi/projective-plane-order-18-small-words): small words in the binary code of the plane, and the computer searches used by the collineation paper.

License: CC BY 4.0.
