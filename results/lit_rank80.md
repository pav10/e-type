# Rank 80: literature, MW80 and its dual, SL₂(41)-lattices, other Mordell–Weil lattices (25 Dec 2026)

Goal: an even lattice L of rank 80 with min(L)·min(L*) ≥ 80. Labels: **[src]** read in the source, **[comp]** own
computation (exact unless stated), **[proof]** own argument, **[sketch]** own argument with steps not written out in full,
**[mem]** from memory, not checked.

## 0. Summary

| lattice | rank | min L | det | min L* | min L·min L* |
|---|---|---|---|---|---|
| MW80 (Shioda, y² = x³ + t⁴² + 1 over F_{41²}(t)) | 80 | 14 | 41¹² | ∈ [70/41, 162/41] | **∈ [23.9, 55.32] < 80** |
| MW80* | 80 | – | 41⁻¹² | – | same as MW80 |
| U: even unimodular lattice with SL₂(41) symmetry (§2.3, new to this repo) | 80 | ≤ 8 (BKZ finds 8) | 1 | = min U | ≤ 64 |
| extremal even unimodular (Bachoc–Nebe ×2, Stehlé–Watkins, Watkins) | 80 | 8 | 1 | 8 | 64 |
| MW(E₄₂) over F_{83²}(t) | 80 | 14 | 83¹² | – | γ = 7.22 < γ(MW80) |
| MW(E₄₂) over F_{125²}(t) | 80 | 14 | 5³⁶ (see §3) | – | γ = 6.79 |
| ℓ-modular, extremal theta series (bounds only) | 80 | ≤ 2 + 2⌊80(1+ℓ)/48⌋ | ℓ⁴⁰ | min L/ℓ | ≤ 64 (ℓ=1), 72 (2), 65.3 (3), **96.8 (5)**, **112 (7)** |

**No known rank-80 lattice is a witness.** The densest known lattice in rank 80 is MW80 (γ = 8.0207, centre density
2^40.14). Its product is at most 55.32 (shown with an explicit dual vector), far below 80. Under the full SL₂(41)
symmetry of MW80 there are only three lattices up to similarity: MW80, MW80* and one even unimodular U. Each has
product ≤ 64. A witness in rank 80 needs γ(L) or γ(L*) ≥ √80 = 8.944, about 11.5 % above every known rank-80 lattice.

## 1. MW80

### 1.1 Construction and verified invariants
- Curve E: y² = x³ + t⁴² + s⁴² over F_{41²} (homogeneous; χ = 7, the p = 41 member of Shioda's family y² = x³ + 1 + t^{p+1},
  p ≡ 5 mod 6). Every fibre is irreducible (type II at the 42 roots of t⁴² + 1, smooth at ∞). Hence ⟨P,Q⟩ = 7 + P·O +
  Q·O − P·Q and ĥ(P) = 14 + 2 P·O ≥ 14 on all of E(K) **[proof, standard height formula]**.
- Polynomial sections **[proof]**: for (ℓ₁; ℓ₂) the rows of A ∈ U₂(F_{41²}), ℓ₁⁴² + ℓ₂⁴² = t⁴² + s⁴², so
  (x, y) = (λℓ₁¹⁴, ±ℓ₂²¹) with λ³ = −1 is a section of height 14.
- `scripts/r80lit_mw80_build.py` **[comp]**: 180 sections span a lattice L′ of rank 80. L′ is even, det 41¹² exactly,
  Smith form (ℤ/41)¹², 41·G⁻¹ integral and even (level 41), LLL diagonal min 14. Gram matrix: `results/r80_mw80_gram.json`.
- Overlattice **[comp + proof]**: L′ ⊂ MW ⊂ L′*, and MW/L′ would be an invariant isotropic subspace of D = L′*/L′ ≅ F₄₁¹².
  Norton's criterion on D (generators: two SU₂ substitutions, one of det of order 42, and x ↦ ωx) finds a 2-dim kernel.
  Every line in it spins to all of D, and the dual kernel vector spins to all of D*. So D is irreducible and
  **MW80 = L′, det 41¹², min 14** (lower bound from the height formula, equality from the explicit sections).
  BKZ-56 on L finds nothing below 14. γ = 14/41^{12/80} = 8.0207. This confirms the formula det p^{(p−5)/3}.
- Symmetry **[proof + comp]**: U₂(41) acts by (t,s) ↦ (t,s)B. Unlike at p = 47, here −I acts as −1 (x has degree 14, y
  has degree 21). The scalars μ₄₂ act through μ₆ (x ↦ c¹⁴x, y ↦ c²¹y), with kernel μ₇. So the image is U₂(41)/μ₇, of
  order 6·|SL₂(41)| = 413 280. SL₂(41) acts faithfully: generators found by closure (order 68 880). The exact integer
  matrices are in `<scratch>/mw80_action.json`.

### 1.2 The dual
- Lower bound **[sketch: the argument of results/lit_rank92.md §1.2 with 47 → 41, using the same standard facts]**:
  √41·L* ≅ E′(K), E′: y² = x³ + (t⁴²+1)⁵. E′ has χ′ = 35 and 42 fibres II* with trivial component groups, so
  ĥ′ ≥ 70 and **min L* ≥ 70/41 = 1.707**, with equality iff E′ has a polynomial section. I checked only that
  det(41G⁻¹) = 41⁶⁸ fits.
- Upper bound **[comp]**, `scripts/r80lit_mw80_dual.py`: pruned BKZ on 41G⁻¹ (fpylll; every norm recomputed with
  integers). BKZ-40 gives 168/41, **BKZ-56 and BKZ-64 both give 162/41 = 3.951** (vector stored in `results/r80_mw80_dual.json`; next 168, 170, 174, … /41). Hence
  **min·min* ≤ 14·162/41 = 55.32**. Gaussian heuristic for L*: ≈ 2.68 = 110/41, i.e. product ≈ 37.6 **[heuristic]**.
- Fixed sublattices **[comp]**, `scripts/r80lit_mw80_fixed.py`: for the 37 subgroup classes H of SL₂(41) and every
  assignment χ(hᵢ) ∈ μ₆ = ⟨−1, ω⟩, I took the twisted fixed lattice {v : hv = χ(h)v} in L and in L*. Twisting is needed
  because −I acts as −1. Best dual vector 170/41 (H = C₅); C₃ gives 176/41. All are weaker than BKZ. In L none is below 14.
  Output: `results/r80_mw80_fixed.json`.

## 2. Neighbours and twists inside the symmetry (SL₂(41)-invariant lattices)

`scripts/r80lit_sl2_41.py` (GAP MeatAxe via subprocess; PARI). Output: `results/r80lit_sl2_41.json`.

### 2.1 The module
- **[comp]** End_{ℚSL₂(41)}(V) has dimension 4, it is noncommutative, and ω ∈ End. The reduced-norm form is positive
  definite with determinant 9/16. Hilbert symbols show ramification exactly at {3, ∞}. So **End = B_{3,∞}** and
  O_L = End(L) ∩ B (integral endomorphisms) is a **maximal order** (determinant of the norm form 9/16 = (3/4)²). Every
  element is a similitude: bᵀGb = nrd(b)·G. The adjoint involution has a 1-dimensional symmetric part (the canonical
  involution). Hence **the SL₂(41)-invariant quadratic form on V is unique up to scaling**: there are no twisted forms.
  The unit group of O_L has order 12 (≅ S̃₃ = 2.S₃ [mem: units of the maximal order of B_{3,∞}]), and it contains −1 and ω.
- With ω added (SL₂(41) × μ₆), End has dimension 2 (ℚ(ω)). The reductions are irreducible at 2 and 5, uniserial at 3
  (πL) and at 41 (12 ⊂ 80), and split as π, π̄ at 7. So **the only SL₂(41)×μ₆-invariant lattices up to similarity are
  MW80 and MW80*** **[comp + sketch]**.

### 2.2 SL₂(41) alone
- **[comp]** L/ℓL as SL₂(41)-module:
  - ℓ = 2, 5, 7: two composition factors of dimension 40, End = M₂(F_ℓ), and ℓ + 1 submodules (P¹(F_ℓ)).
  - ℓ = 3: uniserial.
  - ℓ = 41: composition factors 6, 34, 6, 34; submodules of dimension 6 (42 of them), 12 (1), 40 (42), 46 (42).
- **Classification [sketch]**: L_ℓ = U_ℓ ⊗ ℤ_ℓ² at ℓ = 2, 5, 7, 41 (B splits), where U_ℓ/ℓ is irreducible for
  ℓ = 2, 5, 7 and uniserial (6 ⊂ 40) for ℓ = 41. At 3 the lattice is unique up to π^k. So the local types are: unique at
  ℓ ≠ 41, and at 41 one of {L, L*, mixed}. The mixed type is U_a⊗Λ_a + U_b⊗Λ_b with [Λ_b:Λ_a] = 41. The class number
  of B_{3,∞} is 1 [mem, standard]. Hence **every SL₂(41)-invariant lattice in V is similar to MW80, MW80* or one lattice
  U**.
- Checks **[comp]**:
  - Elements of reduced norm 2 in O_L give exactly the three 2-neighbours (bᵀGb = 2G), so these neighbours are isometric
    to √2·MW80.
  - For every submodule tried (one or two per dimension and prime), ℓL + S has det 41¹² (pure type), 41⁶⁸ (= MW80*),
    or 1 (mixed, from the 6- and 46-dim submodules at 41).
  - BKZ-30 products (upper bounds): 59–77 for the pure ones. These are only bounds: by the isometry above each true value
    equals MW80's, ≤ 55.3. For the mixed ones the bound is 64.

### 2.3 The even unimodular lattice U
- U = 41L + S (S a 6-dim submodule of L/41L), Gram divided by its content. **[comp]** U is even, det 1 and rank 80, and
  BKZ-30 finds vectors of norm 8. Gram matrix: `results/r80lit_sl2_41_unimodular_gram.json`.
- An even unimodular lattice of rank 80 has min ≤ 2⌊80/24⌋ + 2 = 8 [mem: Mallows–Odlyzko–Sloane / Siegel]. So
  **min U = 8 or less, and min·min* = (min U)² ≤ 64 < 80**.
- Aut(U) ⊇ SL₂(41) ∘ C₄. The units of the endomorphism order (an Eichler order of level 41) are ±1, ±i; ω does not
  preserve U. **Open**: is U extremal (no vectors of norm 2, 4, 6), and is it one of the four known extremal lattices? It
  is not obviously Watkins's lattice, whose group contains SL₂(41) ⊗ S̃₃ (S̃₃ of order 12, versus C₄ found here). Settling
  either question needs the paper (blocked) or a long computation. It does not matter for the target, since 64 < 80.

## 3. Other rank-80 Mordell–Weil lattices

`scripts/r80lit_mwq.py p k` → `results/r80lit_mwq_<q>_gram.json`.
- **Family [proof]**: E₄₂: y² = x³ + t⁴² + 1 over F_{q²}(t), q = p^k ≡ −1 mod 42. Pulled back by t = T^r
  (r = (q+1)/42), E₄₂ becomes Shioda's E_q (rank 2q − 2). Galois descent gives MW(E₄₂) = MW(E_q)^σ with the form divided
  by r, where σ: T ↦ ζ_r T. All fibres are irreducible, so the lattice is even of rank 80 with min 14: the section
  (λt¹⁴, s²¹) exists for every q.
- **[comp]**:
  - q = 41 (r = 1): reproduces MW80, det 41¹².
  - q = 83 (r = 2): span of MW164 has det 83²⁶ and is irreducible by Norton, so the span is the full MW164. The
    σ-fixed lattice has det **83¹²**, γ = 7.22.
  - q = 125 = 5³ (r = 3): span of MW248 has det 5¹²⁰ = 125⁴⁰. Norton was inconclusive (no small eigen-kernels), so
    "span = MW248" is **not proved**; det 125^{(125−5)/3} is the value Shioda's formula would give for q. The fixed
    lattice has det **5³⁶ = 125¹²**, γ = 6.79 (if the span is the full MW248).
  - Pattern: det MW(E₄₂/F_{q²}) = q¹², so γ = 14/q^{0.15} decreases with q and **q = 41 is the best of the family**.
    Next members: q = 167, 251, 293, 17³, …
- y² = x³ + t^q − t (Nigam, arXiv:2206.06525 [src], rank 2(q − 1)): at q = 41 the rank is 80. Over F_{41²} it is
  Shioda's surface, because t⁴¹s − ts⁴¹ and t⁴² + s⁴² are both non-degenerate Hermitian binary forms and hence
  equivalent **[proof]**. So it gives the same lattice. Nigam's table has no q = 41 entry.
- Characteristic 3 (Leterrier, arXiv:2107.03064 [src]): ranks 2·3ⁿ (6, 18, 54, 162). Characteristic 2 (Elkies, rank
  2·4^k, PLAN §8.22): 8, 32, 128. Neither family has a rank-80 member. Other surfaces with χ = 7 and supersingular
  Picard number 82 (y² = x³ + f(t), deg f = 42, f a quotient of a Fermat or Hermitian form, e.g. t(t⁴⁰ + 1) in
  characteristic p ≡ −1 mod 240) were not computed. By the q¹² pattern, larger characteristic is expected to give larger
  det **[heuristic]**.

## 4. Literature

- **Chen, "New lattice sphere packings denser than Mordell–Weil lattices", arXiv:1110.1950** [src]: "the known extremal
  unimodular lattices in dimension 80 has center density 2^40 which is slightly lessen than the center density 2^40.14 of
  the known densest lattice (Mordell–Weil lattice) in this dimension", citing Bachoc–Nebe. Chen gives the MW centre
  density ((p+1)/12)^{p−1}/p^{(p−5)/6} for n = 2p − 2. Chen lists no rank-80 construction of his own (his Table 8 has 87,
  89, 91).
- **Nebe–Sloane table** (via the user's paste, PLAN §8.22) [src]: rank 80 entry is MW80, γ = 8.02.
- **Extremal even unimodular, min 8** (γ = 8, product 64; four known):
  - C. Bachoc, G. Nebe, "Extremal lattices of minimum 8 related to the Mathieu group M₂₂", J. reine angew. Math. 494
    (1998) 155–171: two rank-80 lattices (series 20, 40, 80 of levels 7, 3, 1).
  - D. Stehlé, M. Watkins, "On the extremality of an 80-dimensional lattice", ANTS IX, LNCS 6197 (2010): proves
    extremality of a lattice with SL₂(F₇₉) in its group.
  - M. Watkins, "Another 80-dimensional extremal lattice", J. Théor. Nombres Bordeaux 24 (2012) 237–255,
    doi:10.5802/jtnb.795: the lattice of the quaternionic matrix group SL₂(F₄₁) ⊗ S̃₃ (rank 20 over a quaternion order).
  - Sources [src for the list and claims]: Sakamoto arXiv:2609.15633 introduction ("Bachoc–Nebe … two rank 80 extremal
    lattices", "a fourth rank 80 example due to Watkins [Wat12]"); search-result abstracts of the JTNB and ANTS papers.
    The papers themselves are on blocked hosts (numdam, ens-lyon, rwth-aachen).
  - Elkies–Kominers, arXiv:0905.4306 [src abstract]: an extremal type II lattice of rank 80 is generated by its vectors of
    norm 10.
- **ℓ-modular lattices** [mem: Quebbemann; Scharlau–Schulze-Pillot; Rains–Sloane]: for ℓ ∈ {1, 2, 3, 5, 7, 11, 23} a
  (strongly) ℓ-modular even lattice of rank n has min ≤ 2 + 2⌊n(1+ℓ)/48⌋. For n = 80 this gives 8, 12, 14, 22, 28, and
  since L ≅ √ℓ L*, min·min* = min²/ℓ ≤ 64, 72, 65.3, 96.8, 112. So **unimodular, 2-modular and 3-modular lattices
  cannot be witnesses**; this is consistent with results/theta_targets_map.md (proved: no p = 2, 3 targets at rank 80).
  A **5-modular lattice of min ≥ 20** (the target (5; 40; 20, 20), PLAN §8.32 and results/aut_types80.md) or a
  **7-modular lattice of min ≥ 24** would be a witness. I found no rank-80 5- or 7-modular lattice in the accessible
  literature (arXiv searches: "dimension 80" lattice, "rank 80" lattice, modular lattice dimension 80, SL₂(41) lattice;
  nothing relevant beyond the items above). Bachoc–Nebe's 3-modular min-8 lattice has rank 40, not 80.
- No rank-80 lattice with γ > 8.0207 was found in any accessible source.

## 5. Not accessible / not done
- Not accessible (blocked hosts): Shioda AJM 113 (1991); Bachoc–Nebe 1998; Stehlé–Watkins 2010; Watkins 2012; Nebe 1997
  (the "SL₂(41) ⊗ S̃₃" and "C₄ × C₄₁:C₄₀" candidates mentioned in the Bachoc–Nebe abstract snippet); the Nebe–Sloane
  catalogue pages.
- Not done:
  - exact min MW80* (needs a polynomial section of E′, or a 80-dim enumeration);
  - min U = 8 (extremality) and the isometry class of U;
  - invariant lattices for proper subgroups of SL₂(41) (large families, as in PLAN §8.35);
  - rank-80 MW lattices of other surfaces (§3);
  - proof that span = MW248 at q = 125.
