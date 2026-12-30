# Order 18 with a collineation: the pseudo-model principle, and 46 ideas from distant fields

> One of the approaches that did not work; see the [README](../README.md) of this folder. The pseudo-models PM1–PM10 it refers to are defined [there](../README.md#pseudo-models). Programs: [`../code/order18-far-fields/`](../code/order18-far-fields/) (`checks.py`, `krein.py`, `k6.py`, `twins_padic.py`). English summary of two working logs (2026-12-09 and 2026-12-12) on planes of order 18 admitting a collineation of order 5, 7 or 19. Labels: [proved] hand proof (not independently re-checked), [comp] computed, [heur] heuristic. The 46 ideas are rows W1–W46 of the tables in this folder's README; the candidate obstructions of §3 are rows R1–R7.

**Status.** Not peer reviewed, not formalised. Derivations and programs were made by AI (Claude, Anthropic). No collineation type was removed by anything in this note.

**Numbering.** These logs used their own numbering: their PM1 = p-adic twin (README PM2), their PM2 = "collapsed" model below (specific to order 18, p = 19; not in the README list), their PM3 = averaged pair lifts (below; a form of README PM3), their PM4 = local random model (README PM3).

## 1. Pseudo-models for orbit-matrix lifting (order 18)

* **p-adic twins [proved].** For p ∈ {7, 19} and every k there is a prime q ≡ 18 (mod p^k), and PG(2, q) has a collineation of order p with the same fixed structure (p = 7: none, via the Singer group; p = 19: an antiflag, via F_{q²}^*). Hence any condition "f(n) ∈ Z_(p)" or "f(n) ≡ 0 (mod p^j)" derived for all n from the plane axioms and orbit counting holds at n = 18, whatever the p-power denominator. For p = 5 (fixed PG(2, 3)) only q = 243 ≡ 18 (mod 25) works, so up to mod 5^{2−a}. Smallest twins (`twins_padic.py`): p = 7: 67, 1733, 31231 for mod 49, 343, 7⁴; p = 19: 379, 34313, 1694191.
* **Collapsed model, p = 19 [proved].** Setting all labels of the orbit-matrix lift to 0 gives F₀ = K|_V with F₀F₀* = 18I exactly. So every condition that uses F only through the unitary relation and F(1) = K (Hermitian form, determinant, Smith form, Hasse, ranks mod 2 and 3, up to the genus) is automatic once K is admissible. The 17-adic gluing Z^17 ⊋ A_16 ⊕ Zj distinguishes the real lift (acts by −1 on the discriminant group) from F₀ (+1); whether a global solution with −1 exists was not decided.
* **Averaged pair lifts [proved].** If every pair of rows lifts, averaging over the multipliers gives pair distributions with consistent one-point marginals, so Sherali–Adams level 2 (point-marginal form), second-moment SDP, Delsarte-type LP and symmetrised Lasserre level 1 are automatically feasible.
* **Local random model [heur + comp].** Conditions on r rows hold when the expected number E_r ≫ 1; for p = 19, E_3 ≥ 10^8.6 and the border is r = 4 (E_4 ≈ 10^−2.7).

**Shape an effective obstruction must have:** it must use that 18 is not a prime power, or an inequality; 2- and 3-adic information only globally; the permutation shape of the labels (positions, not values); and three or more rows jointly (four for p = 19).

**Theorem M5 [proved]: no gap for integral relaxations.** In the signed system Q_x ∈ Z^{m×m} with Σ Q_x = K, Σ Q_xQ_xᵀ = (p−1)I, …, the diagonal alone forces every entry into {0, 1} (Σe² = n = Σe and e² ≥ e over Z), then the Q_x are permutations. "Integrality plus positivity, globally" is the original problem; there is no intermediate integral level. The candidate "pairs representation" was rejected by the principle without testing (its new unknowns are determined by pairs of rows).

**Toy calibration [comp] (n = 10, p = 11, 16 admissible K that do not lift, by Whitesides).** All 576 pairs lift; of 76 dead triples, 0 die using large cells only, 20 using rows containing a large cell, all 76 in the full system — most deaths come from one-point cells. The full signed system is UNSAT in 12–27 s per K (CP-SAT), i.e. it reproduces Whitesides. At n = 18 the three-row system did not finish in 10 minutes; not run further. Estimate for a structural theorem along these lines: ≤ 1 %.

## 2. 46 ideas from distant fields

Topology and homotopy (order complex, Lefschetz numbers, Quillen–Brown projectivity, matroid complexes, Riemann–Hurwitz for the incidence graph), Ihara zeta and L-functions, spanning trees, Burnside ring, codes over F_p with p ∤ n, deformation over Z[√2], equivariant Construction A, genus-2 enumerators, Krein conditions, flag algebras, entropy inequalities, Lasserre, Chevalley–Warning, Nullstellensatz over F₁₉, uncertainty principles, Steiner ETFs, Bush-type Hadamard matrices, MUBs, orthogonal rank, quantum automorphism groups, quantum Latin squares, oriented / tropical matroids, foundations of matroids, 3-design extensions, MacNeish products, quadrangle-generated subplanes, reduction to order-6 objects, planar ternary rings with automorphisms, fusion systems, forced multipliers.

**Outcome.** 41 were dropped at triage, the other 5 failed on checking (a few seconds of computation each, `checks.py`, `krein.py`). Common causes: (i) determined by the fixed-structure data (Lefschetz, Smith, Brauer), hence the same as for the twin; (ii) linear/functorial objects built from A whose conditions reduce to the permutation character or the rational class of A (Hall–Ryser, Hasse); (iii) a restatement as a 0/1 existence problem of the same difficulty. Order-18-specific material (n ≡ 2 mod 4, 9 | n, N = 7³, n ± 1 prime, no involution) did not get through the net (ii) [heur]. Two by-products: objects built from n ≡ 2 (mod 4) and Hadamard matrices are automatically compatible with σ; and the consequence for Bush-type Hadamard matrices does not vanish at n = 18 (order 324 exists by a known construction, per the literature check of that log).

## 3. Restart condition

A tool that decides the four-row 0/1 system (estimated 10^20 nodes per instance) about 10^12 times faster, or an inequality-type obstruction that uses that 18 is not a prime power.
