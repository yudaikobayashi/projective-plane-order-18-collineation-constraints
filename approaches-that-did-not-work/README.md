# Approaches that did not work: order 18

Ideas from distant fields, and conditions on lifts of orbit matrices, that were tried in December 2026 on planes of order 18 with a collineation of order 5, 7 or 19, and why they stopped. No collineation type was removed by anything here. The section "Limits of arithmetic methods" of the [paper](../paper/main.pdf) treats a related question with proofs.

The order-18 records number the pseudo-models differently (their PM1 = twin, PM2 = a "collapsed" model specific to orbit matrices, PM3 = averaged pair lifts, PM4 = local random). The tables below use the numbering of the next section; the note explains both.

An integral relaxation of orbit-matrix lifting with integrality and positivity imposed globally turned out to be the original problem (M5 of the note): there is no intermediate level.

**Not peer reviewed, not formalised. Derivations and programs were made by AI (Claude, Anthropic). Most items were examined once.** Nothing in this folder proves or disproves the existence of a plane, and nothing outside this folder depends on it.

Labels in the notes: [lit] read in a primary source; [rec] taken from earlier working records; [comp] computed; [hand] hand argument, not independently re-checked unless stated; [est] estimate; [mem] from memory, not checked.

## Pseudo-models

We call *pseudo-model* an object that is not a projective plane of order n but shares a large part of the structure of one. An argument that a pseudo-model satisfies cannot prove non-existence. Before working on an idea, check that it uses a property that each of them lacks. The numbering is that of the working records; those not needed here are left out.

| | pseudo-model | definition | what it passes | how to kill it |
|---|---|---|---|---|
| PM1 | rational / p-local equivalent | a rational matrix A with A Aᵀ = AᵀA = nI + J (exists whenever Bruck–Ryser holds); more strongly, p-adic integral solutions for every p (the genus of the lattice) | everything functorial in A over Q or Z_p: Hasse invariants, Hermitian forms, Smith forms locally, characteristic polynomials, ranks of linear functors, local lattice invariants | use integrality *globally* (classes, positions of entries), not only locally |
| PM2 | p-adic twin | for p ∤ n: PG(2, q) with q a prime, q ≡ n (mod p^k) (Dirichlet), for any k | every identity "f(n) ≡ 0 (mod p^j)" or "f(n) ∈ Z_(p)" that is derived for all planes from the axioms by counting (any denominator); with a collineation, the twin can be chosen with the same fixed structure (order 18: p = 7, 19) | use the arithmetic of the prime divisors of n, an inequality, or a congruence to a modulus at which n has no prime-power neighbour (modulo 16: n ≡ 6, 10, 12, 14; modulo 9: n ≡ 6) |
| PM2′ | twin on the side p ∣ n | PG(2, p^a) for p^a ∥ n | the local structure of the p-adic code of the plane | couple information at two different primes |
| PM3 | local random model | the first-moment ("expected number") model of a plane: conditions on configurations of small radius | every condition of radius r as long as the expected number of solutions is ≫ 1. Calibrations: Glynn-type counting acts only at about n + 1 to n + 2 points; the order-10 searches die where the expected count drops below 1; for order 18 with a collineation of order 19 the border is at 4 rows | global quantities, or a computation that goes past the border (which is what the order-10 search did) |
| PM4 | the case m = 1 | for n = pm with p ∥ n: the same argument applied with m = 1, i.e. to a plane of prime order p, where planes exist | every argument that does not use m > 1. Such an argument would prove something false, or prove that all planes of prime order are Desarguesian. Neighbouring sizes play the same role (n = 2 for order 10: Fano plane, [8, 4, 4] code; m = 3 for GH(4m; EA(4)), see PM9) | use m > 1 essentially, or be empty for prime orders |
| PM5 | Type II integral solutions | integral A with A Aᵀ = nI + J that are not incidence matrices after sign changes (Ryser; Hall–Ryser for n = 10; Johnsen 1966). Exist for n = 2, 4, 8, 10, 12, 18, 20, 26, 50; for n = 12, 20 a simple construction from a Hadamard matrix of order n | the row lattice, integrality, positivity of rows, everything that uses A only through A Aᵀ | the 0/1 property of columns: the extended column code doubly even, the 2-adic quadratic form q_w (normality) |
| PM9 | GH(12; EA(4)) | the generalized Hadamard matrix of order 12 over Z₂², which exists | every invariant of GH(4m; EA(4)) derived for all odd m (relevant because a (C, ℓ)-transitive plane of order 20 gives a GH(20; EA(4))) | use m = 5 |

## Methods

50 rows covering 56 candidates. Columns: *why it stopped*; *stopped by*: a pseudo-model (previous section) or the kind of fact ("automatic" = holds in every plane-like object for a formal reason; "restatement" = equivalent to the original problem; "size" = beyond computation; "wrong direction" = gives upper bounds where lower bounds are needed); *odds*: the subjective estimate recorded at the time that the direction leads to non-existence ("—" = none recorded). "This row only" means that no note describes the idea further. The identifiers are those of the working records.

### Linear, rational, integral and p-adic data of the incidence matrix

| id | method | aim | why it stopped | stopped by | odds | note |
|---|---|---|---|---|---|---|
| W1 W4 W7 | Euler characteristic, Lefschetz numbers, homotopy type of the order complex, of the nerve of the cover by lines, or of the simplicial set | conditions on n with a collineation | the complex is a wedge of n³ circles; Lefschetz numbers depend on the fixed structure only | PM2 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W2 | First homology of the incidence graph as an analogue of the Steinberg module over Z_p[σ] | Tate cohomology conditions | determined by the permutation modules of points, lines and flags | PM2 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W3 | Projectivity of the Lefschetz module (Quillen, Brown) | the same | the fixed complexes are not acyclic, so the hypothesis fails | hypothesis not forced | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W5 | Top homology of the independence complex of the matroid as a σ-module | the same | determined by the fixed part | PM2 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W6 | Riemann–Hurwitz for the quotient of the incidence graph | integrality | always an integer (computed for orders 5, 7, 19 of σ) | automatic | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W8 | Genus of a surface embedding of the incidence graph | lower bound against upper bound | determined by the parameters; does not use the 0/1 property | polynomial in n | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W9 | Incidence Hopf algebra, Möbius inversion | new counting identities | the identities are automatic | PM2 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W21 W24 | Ihara zeta function, non-backtracking spectrum, spectral measure of A Aᵀ (free probability) | a spectral obstruction | determined by n | polynomial in n | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W22 | Artin–Ihara L-functions twisted by σ | zeros against the lifting conditions | equivalent to M_χ M_χ* = nI, which is the lifting condition | restatement | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W23 | Number of spanning trees of the graph and of the quotient | integrality | determined by the spectrum | polynomial in n | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W32 | Points minus lines in the Burnside ring | a virtual G-set obstruction | zero for cyclic groups (Brauer) | PM2 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W37 | Codes over F_p for p not dividing n | small words | the code is 1^⊥ or everything | empty | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W38 | Deformation of A to a unitary matrix over Z[√2] (n = 18) | local conditions on Hermitian forms | reduces to rational (Hasse) conditions | PM1 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W39 | Equivariant Construction A from the Type II binary code | genus conditions with an automorphism | automatic for every coordinate permutation | PM1 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |

### Codes, weight enumerators and cubic forms

| id | method | aim | why it stopped | stopped by | odds | note |
|---|---|---|---|---|---|---|
| W40 | Genus-2 (Siegel) weight enumerator | non-linear forcing | too many free coefficients already in genus 1 for n = 18 | size | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| X4 | Lam's method for n ≡ 2 (mod 4), n = 18, 26, 34 | transfer the order-10 proof | free Gleason coefficients 10, 23, 41 (2 for n = 10); the first case starts from one-factorisations of K₂₀ | size | < 0.01 % | [order-12-codes-and-scale](https://github.com/yudaikobayashi/projective-plane-order-12-additive-loop-not-group/blob/main/approaches-that-did-not-work/notes/order-12-codes-and-scale.md) |
| X5 | Integral lattices and theta functions at level 6 (Construction A, n = 18) | modular forms | does not use the 0/1 property | PM5 | — | this row only |

### Counting of configurations, association schemes, LP and SDP

| id | method | aim | why it stopped | stopped by | odds | note |
|---|---|---|---|---|---|---|
| W26 | Krein conditions for the configuration with a collineation | delete types | the structure is unknown, no numbers | not computable | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W27 | Flag algebras | upper bounds | asymptotic; for fixed n the same as for prime powers | PM2, PM3 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W28 | Entropy, Shearer, Hölder | inequalities | hold with room for prime powers | PM2 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W29 | Lasserre / doubly non-negative relaxations | an infeasibility certificate | does not detect the infeasible case at n = 10 | PM3 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W30 | Chevalley–Warning for the relaxation over F₂ | existence of small solutions | "intersections odd" is a huge family | 0/1 not used | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W31 | Combinatorial Nullstellensatz over F₁₉ | order-19 collineation of n = 18 | no field coordinates outside one line | hypothesis not forced | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W25 | Uncertainty principle for Fourier transforms on Z_p | supports of lifts | contained in the lifting condition | restatement | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| X7 | Three-point SDP for a plane of order 18 with a collineation | delete types | strictly feasible, also for types already excluded by other means | PM3 | — | this row only |

### Equivalent or implied objects: Hadamard matrices, frames, quantum objects, buildings, matroids

| id | method | aim | why it stopped | stopped by | odds | note |
|---|---|---|---|---|---|---|
| W19 | Steiner equiangular tight frame from a plane and a Hadamard matrix of order n + 2 | regular two-graph conditions | integrality, Krein and absolute bounds all hold, also for n = 6 and 10 | automatic | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W43 | Bush-type Hadamard matrix of order n², balancedly multi-splittable matrices | non-existence of the image | order 324 exists; the splittable version is equivalent to the plane | restatement | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W15 | Complex mutually unbiased bases of dimension n from a plane | non-existence of MUBs | no implication (dimension n² instead) | no implication | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W16 | Orthogonal rank | dimension bound | not computable; no difference from prime powers seen | not computable | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W17 | Quantum automorphism group, quantum isomorphism | compare planes | nothing to compare with | hypothesis not forced | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W18 | Orthogonal decomposition of R^{n²} into class spaces | spectral conditions | holds for every plane | automatic | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W20 | Quantum Latin squares, unitary error bases | obstruction | no implication from a plane | no implication | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W10 W11 W13 | Oriented matroids; representability over fields; realisation over C (Sylvester–Gallai) | non-realisability | the same for all n (or for all non-Desarguesian planes) | nothing on n | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W12 | Tropical (valuated) matroid | constraints | the trivial valuation always exists | empty | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W14 | Foundation / Tutte group of the matroid | a "field of order n" | not computable for n = 18 at the time; later: trivial inner Tutte group for non-Desarguesian planes (Dress–Wenzel, Grundhöfer) | empty | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |

### Theorems and structures that produce prime powers; ovals, algebra, extensions

| id | method | aim | why it stopped | stopped by | odds | note |
|---|---|---|---|---|---|---|
| W41 | Extension of the plane to a 3-design | extension theorem | not forced (only n = 2, 4 extend) | hypothesis not forced | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W42 | Products with affine planes (MacNeish) | composite structure | nothing follows | 0/1 not used | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W45 | Subplanes generated by quadrangles, free action of Aut Π | congruences | automatic by Burnside | PM2 | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W44 | Reduction to objects of order 6 (TD(4,6), Mendelsohn systems), n = 18 | small non-existence | not forced | hypothesis not forced | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W46 | Planar ternary ring with an automorphism | algebra of the loops | loops are too free | restatement | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W33 W34 | Fusion systems, Brown's theorem; Feit–Thompson | restrict Aut Π | statements on the group only; consistent, or already used | nothing on the plane | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W35 | Combine an order-19 and an order-17 homology to a cyclic affine plane (n = 18) | contradiction | the order-17 homology is not forced | hypothesis not forced | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| W36 | Forced multipliers −1 or 3 | restrict lifts | already treated | known | — | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |

### Conditions on lifts of orbit matrices

| id | method | aim | why it stopped | stopped by | odds | note |
|---|---|---|---|---|---|---|
| R1 | p-adic divisibility of configuration counts with a collineation of order 7 or 19 | delete the type | twins PG(2, q) with q ≡ 18 modulo p^k carry the same collineation | PM2 | ≤ 1 % | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| R2 | Hermitian, determinant, Smith and Hasse conditions on F F* = 18 I | the same | the collapsed matrix K satisfies them exactly | PM1 (collapsed) | ≤ 1 % | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| R3 | Conditions on pairs of rows (Sherali–Adams, Delsarte, first Lasserre level) | the same | averaging pair lifts over multipliers makes them feasible | PM3 (pairs) | ≤ 1 % | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| R4 | Conditions on three rows | the same | expected number ≥ 10^8.6; the border is at four rows (about 10^−2.7) | PM3 | ≤ 1 % | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| R5 | Integral relaxation with entries −1, 0, 1 | an intermediate problem | row sums and norms force 0/1: equivalent to the problem | restatement | ≤ 1 % | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| R6 | Representation on pairs instead of points | positivity plus integrality | the entries depend on pairs only | PM3 (pairs) | ≤ 1 % | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |
| R7 | Skeleton relaxation (large cells only) | cheap filter | in the toy case n = 10, p = 11 it finds 0 or 20 of 76 contradictions | too weak | ≤ 1 % | [order-18-meta-principle-and-far-fields](notes/order-18-meta-principle-and-far-fields.md) |

## Literature

Only what the records mark as read in the primary text is listed as read.

**Read (full text or the parts stated).** Lam, Thiel, Swiercz 1989 (order 10). Lam, *The search for a finite projective plane of order 10*, Amer. Math. Monthly (HTML version). Johnsen, Pacific J. Math. 17 (1966), pp. 97–98. Kaplan, Kimport, Lawrence, Peilen, Weinreich, arXiv:1612.05246 (Glynn's algorithm).

**Not read (abstract only, through a secondary source, or from memory).** Ryser 1952 and Hall–Ryser 1954 (through Johnsen; the originals were not obtained, so nothing here depends on their exact statements). Thompson 1980, Mathon 1981, De Clerck 1979 (through Bamberg–Klawuhn). Glynn 1988 (through Kaplan et al.). Kharaghani–Suda, arXiv:2211.02410 (abstract).

## Files

* `notes/`: the notes linked above.
* `code/`: small check programs and recorded outputs; see [code/README.md](code/README.md).
* The same kind of record in other repositories: [nets, the rank conjecture, integral lattices and invariants](https://github.com/yudaikobayashi/projective-planes-moorhouse-rank-conjecture/tree/main/approaches-that-did-not-work); [orders 12 and 10, counts of configurations, even order](https://github.com/yudaikobayashi/projective-plane-order-12-additive-loop-not-group/tree/main/approaches-that-did-not-work); [order 20, GH(20; EA(4))](https://github.com/yudaikobayashi/projective-plane-order-20-solvable-collineation-group/tree/main/approaches-that-did-not-work); order 11: [§7 here](https://github.com/yudaikobayashi/projective-plane-order-11-collineations#7-approaches-that-did-not-work) and [§8 here](https://github.com/yudaikobayashi/projective-plane-order-11-group-triangle-net#8-approaches-that-did-not-work).
* Licence: text CC BY 4.0, code MIT (`code/LICENSE`).
