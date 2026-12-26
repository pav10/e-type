# Rank 84: literature, Mordell–Weil lattices, tensor and ideal-lattice controls (26 Dec 2026, agent U)

Goal: an even lattice L of rank 84 with min(L)·min(L*) ≥ 84. Primary target: extremal 3-modular lattice, det 3⁴², min 16
(256/3 = 85.33), i.e. γ ≥ 9.2376. Labels: **[src]** read in the source, **[comp]** own computation (exact unless
stated), **[proof]** own argument, **[sketch]** own argument with steps not written out, **[heur]** heuristic,
**[mem]** from memory, not checked. All "min ≤" entries are upper bounds from explicit vectors whose norms were
recomputed in exact integers; no lower bound on a minimum is claimed except where stated.

## 0. Summary

| lattice | file | det | min L | min L·min L* |
|---|---|---|---|---|
| MW84 = MW(y² = x³ + t⁴³ + 1 / F_{257²}(t)) (§2.1) | `r84lit_mw84_q257_gram.json` | 257¹⁴ [comp] | **16** (≥ 16 [proof], vector of norm 16 [comp]) | **≤ 38.60** (dual vector 620/257 [comp]) |
| 3-modular ideal lattices over ℚ(ζ₁₂₉), ideals 𝔓^a, 44 lattices (§4.1) | `r84lit_ideal129_m129_strong_best_gram.json` (a = 0) | 3⁴² | ≤ 10 (a ≡ 0 mod 7), ≤ 8, ≤ 6, ≤ 4 (a ≡ ±2, ±3, ±1 mod 7) | ≤ 33.33 |
| same over ℚ(ζ₁₄₇), 44 lattices (§4.1) | `r84lit_ideal129_m147_best_gram.json` | 3⁴² | ≤ 4 | ≤ 5.33 |
| principal ideal lattices over ℚ(ζ₁₇₂), ℚ(ζ₁₉₆), det 3⁴², not modular a priori (§4.2) | `r84lit_ideal_m172_best_gram.json`, `…m196…` | 3⁴² | ≤ 8; ≤ 4 | ≤ 21.33; ≤ 5.33 |
| K12 ⊗_{ℤ[ω]} M7 (§3.1) | `r84lit_tensor_K12xM7_gram.json` | 3⁴² | 4 (exact) | 5.33 |
| A₂ ⊗_ℤ U₄₂, U₄₂ unimodular of min 4 (§3.2, not built) | – | 3⁴² | 8 if U₄₂ exists [proof + mem] | 21.33 |
| Chen's analogous Craig lattice with code (arXiv:1110.1950) [src] | – | – | – | γ = 7.367 (centre density 2^37.006); dual not known to us |
| extremal 3-modular (target; existence open) | – | 3⁴² | 16 | 85.33 |

- **Best γ at rank 84 on file is still Chen's 7.367 [src].** Best γ of a lattice built here: MW84, γ = 16/257^{1/6} =
  **6.3455** (exact minimum). Predicted, not built: the characteristic-2 Mordell–Weil lattice of y² + y = x³ + t⁴³, det 2⁹⁸,
  γ = 7.127 if its minimum is 16 [heur].
- **Best upper bound on min·min\* among the lattices built: 38.60 (MW84). No witness; nothing above 46 % of 84.**
- The 3-modular min-16 question is **open in the literature we could reach** (§1); neither the scalar theta series nor the
  Kubischta–Teixeira mod-2L test excludes it [comp].
- New structural remark (§2.3) [heur + sketch]: the Mordell–Weil lattice of y² = x³ − x + t⁴³ over F_{3⁴²}(t) should be
  9·Λ with Λ an even 3-modular ℤ[ω]-lattice of rank 84, and Λ should be one of the 44 ideal lattices of §4.1, all of which
  have min ≤ 10. So this natural characteristic-3 candidate is (conditionally) not extremal.

## 1. Literature

Search: arxiv.org search pages (all fields) for combinations of "3-modular", "extremal", "modular lattices", "Eisenstein",
"Hermitian unimodular", "dimension 84", "Mordell–Weil", "sphere packing"; abstracts and PDFs from arxiv.org.
Not reachable: www.math.rwth-aachen.de (Nebe–Sloane catalogue, Jürgens's thesis), journals. export.arxiv.org is blocked.

### 1.1 Density in dimension 84
- **Chen, arXiv:1110.1950** [src, §4 and Table 2]: "analogous Craig lattice" A₈₄^(10,89) with centre density 2^36.006;
  with the binary [84,1,84] code (Theorem 2.4) centre density **2^37.006**, i.e. γ = 4·δ^{2/84} = 7.367. Previous
  record quoted there: Shimada, 2^30.795 (γ = 6.65), "long computation of algebraic geometry over finite fields"
  (Shimada, *Lattices of algebraic cycles on Fermat varieties in positive characteristics*; not accessible).
  Chen's lattices are not modular; no information on duals.
- Nebe–Sloane table (PLAN §8.22, user's paste) [src]: nothing listed at 84 besides the above.
- No arXiv paper found with a denser rank-84 lattice, nor with any 3-modular lattice of rank 84 and min ≥ 10.
- Sphere-packing bounds: the linear-programming bound allows γ₈₄ up to about 11.5 [mem, from the project skill notes;
  Cohn's table not re-read], so γ = 9.24 is not excluded.

### 1.2 Extremal 3-modular lattices
- **Nebe, "Automorphisms of modular lattices", arXiv:1910.06587** [src]: table of known extremal strongly ℓ-modular
  lattices up to dimension 48. Level 3: classification complete up to dimension 18; counts 1, 1, 1, 2, 3, 1, 1, 6, 37
  for n = 2, …, 18; ≥ 100 (n = 20), ≥ 10³ (22), ≥ 1 (24), ≥ 6 (26), ≥ 9 (28), ≥ 2 (30), ≥ 33 (32), ≥ 100 (34), **"?" at 36**,
  "?" at 38, ≥ 1 at 40 (Bachoc–Nebe), "?" at 42, 44, 46, 48. §8: "36 is the only jump dimension, where the existence
  of an extremal lattice of minimum 8 is still open"; an extremal 3-modular lattice of rank 36 has no automorphism of
  prime order ≥ 11 (Jürgens's thesis; Nebe). The table stops at 48; **rank 84 is not discussed.**
- Jump dimensions for ℓ = 3 are the multiples of 12; extremal lattices are known in jump dimensions 12 (K12), 24 only.
  So min 16 at rank 84 asks for the 7th jump dimension while the 3rd is open. [src: same paper]
- **Nebe, "Gitter und Modulformen", math/0211233** [src, Satz 8.1 quoting Bachoc–Venkov]: for an extremal 3-modular
  lattice of rank 2k with k ≡ 0 mod 6, every layer is a spherical 5-design. Rank 84 has k = 42: the target would be
  strongly perfect.
- **Kubischta–Teixeira, arXiv:2612.22402** [src]: an elementary obstruction (vectors of norm < 2·min are pairwise
  incongruent mod 2L up to sign; norm mod 4 fixes the class type) settles nine cases at levels 11, 14, 15. Level 3 is not
  treated. **Applied here to rank 84 [comp]** (`scripts/r84lit_theta.py`): the extremal theta series is
  1 + 119 421 161 244 q⁸ + 12 343 472 418 816 q⁹ + 958 224 043 687 680 q¹⁰ + … (q = norm/2), all coefficients up to
  norm 120 non-negative; pairs of norm ≡ 0 mod 4 below 32 (plus the norm-32 term/168): 4.7·10²⁰ + 1.3·10²¹ against
  2⁸³ ± 2⁴¹ ≈ 9.7·10²⁴; pairs of norm ≡ 2 mod 4: 7.9·10²¹. **The test is far from binding (ratio < 10⁻³).**
  The ring used (θ_{A₂}, (η(z)η(3z))⁶) reproduces K12 (756, 4032, 20412) and rank 24 (26208) [comp].
- The extremal 3-modular theta series has non-negative coefficients (checked to norm 120) for every even rank 72–122
  [comp], so the scalar test never bites in this range (consistent with PLAN §8.32).
- Hentschel–Krieg–Nebe, arXiv:0903.4334 [src abstract/intro]: ℤ[ω]-lattices that are even unimodular ℤ-lattices,
  rank 12 over ℤ[ω]; no statement about rank 42. Feit's classification of unimodular Eisenstein lattices (rank ≤ 12,
  J. Algebra 52 (1978)) is cited there; not accessible. No source on Hermitian unimodular ℤ[ω]-lattices of rank 42 found.
- Coulangeon–Nebe, arXiv:1201.1832 (tensor products): no rank-84 statement found by text search.
- Siegel modular form / Hermitian theta arguments excluding (84, 3, 16): **none found**; we did not find the question
  treated anywhere. This is "not found", not "does not exist".

## 2. Mordell–Weil lattices of rank 84

### 2.1 Which members have rank 84
- y² = x³ + t^m + 1 (p ≥ 5), supersingular case: rank = 12χ − 4 − Σ(m_v − 1), χ = ⌈m/6⌉. For m = 43: χ = 8, 43 fibres of
  type II and a fibre II* at ∞, so **rank 84**; the trivial lattice is U ⊕ E₈, the Mordell–Weil group is torsion-free,
  the lattice is even and ĥ(P) = 16 + 2(P·O) ≥ 16 [proof, standard]. m = 44 gives rank 86 (IV* at ∞), m = 42 rank 80.
  Supersingular iff p^ν ≡ −1 mod 258 for some ν: p = 257, 773, … (ν = 1), p = 179, 467 (ν = 3), p = 5 (ν = 21), ….
  Shioda's own family (m = q + 1) has rank 2q − 2 = 84 only for q = 43, which is ≡ 1 mod 6: not supersingular.
- Characteristic 2: y² + y = x³ + t⁴³ is a quotient of y² + y = x³ + T¹²⁹ (129 = 2⁷ + 1); rank 84 expected [heur].
  Elkies' family proper (rank 2q, q = 4^k) has no rank-84 member.
- Characteristic 3: y² = x³ − x + t⁴³ (43 | 3²¹ + 1), rank 2·42 = 84 [heur, same count as Leterrier arXiv:2107.03064,
  whose family m = 3ⁿ + 1 has ranks 6, 18, 54, 162 only].
- Not examined: non-isotrivial Delsarte surfaces, j = 1728 twists (reducible fibres III give a factor 2^{#fibres} in the
  narrow lattice), Dummigan's determinants paper (Amer. J. Math. 1995, not accessible).

### 2.2 MW84 over F_{257²}(t), built [comp]
`scripts/r84lit_mw84_build.py 257` (18 min with the optional Norton step, 4.5 min without).
- t = T⁶ pulls E₄₃ back to Shioda's E₂₅₇: Y² = X³ + T²⁵⁸ + 1. 582 unitary sections (97 orbits of σ: T ↦ ζ₆T) span a
  lattice of rank 512 with discriminant group (ℤ/257)⁸⁴, i.e. det 257⁸⁴ = 257^{(p−5)/3}, Shioda's determinant of the
  full lattice [src via PLAN §8.22]; hence the span is MW(E₂₅₇). (The Norton test in the script was inconclusive: the
  discriminant module is not absolutely irreducible for the generators used, so no 1-dimensional kernels occur.)
- MW(E₄₃) = MW(E₂₅₇)^σ with the form divided by 6 [proof: Galois descent, as in results/lit_rank80.md §3]:
  **rank 84, even, det 257¹⁴, discriminant group (ℤ/257)¹⁴** — `results/r84lit_mw84_q257_gram.json`.
- `scripts/r84lit_mw84_dual.py 50 56 64`: BKZ-64 finds four vectors of norm 16, so **min = 16 exactly** and
  γ = 16/257^{1/6} = **6.3455**. Dual: vector of norm 620/257 = 2.4125 (BKZ-56; BKZ-64 gave 676/257), so
  **min·min\* ≤ 16·620/257 = 38.60** — `results/r84lit_mw84_q257_dual.json`. (Gaussian heuristic for L*: 2.08.)
- Other characteristics (`scripts/r84lit_artin.py`, §2.3): det p¹⁴ for p ≡ −1 mod 258, so p = 257 is the best of these
  (p = 773: γ = 5.28); ν = 3 gives det p⁴² (γ < 1.2 with min 16; true minimum unknown but the lattices are much sparser).

### 2.3 Discriminants from the F-crystal [heur], and the characteristic-3 candidate
`scripts/r84lit_artin.py`. The torus action splits H² into rank-one eigenspaces permuted by Frobenius; with steps
h_i ∈ {0, 1, 2} along an orbit the Tate module is ⊕ p^{v_i − min v}, v_{i+1} = v_i + h_i − 1, and
disc NS = p^{2σ₀}, σ₀ = Σ (v_i − min v).
- Odd p, y² = x³ + t^m + 1: reproduces every determinant we know: 41¹² (m = 42), 47¹⁴ (48), 29⁸ (30), 83¹² and 5³⁶
  (m = 42, q = 83, 125; results/lit_rank80.md), 257⁸⁴ (m = 258) and **257¹⁴ for m = 43 (predicted before the lattice
  was built, then confirmed [comp])**.
- p = 2, y² + y = x³ + t^m: the naive product crystal overshoots Elkies' determinants (1, 2¹⁶, 2¹²⁰ for m = 5, 17, 65)
  by exactly rank/2 in σ₀. With that correction m = 43 gives det 2⁹⁸, **γ = 16/2^{7/6} = 7.127 if min = 16**
  (Gaussian heuristic 11.8 < 16, so min = 16 is likely). Below Chen's 7.367. **Not built.**
- p = 3, y² = x³ − x + t^m, as a ℤ[ω]-lattice (ω: x ↦ x + 1), π = √−3: steps = (base-3 digit of ⟨3^i b/m⟩) − 1.
  Calibration: m = 4 → det 3⁻¹ (E₆*), m = 5 → 1 (E₈), m = 7 → 3⁶ with discriminant module (ℤ[ω]/π)⁶ (the genus of K12),
  m = 10 → 3³, m = 28 → 3²³ (narrow lattice 3²⁵, min 10: γ = 6.013 = Leterrier's value for rank 54 [src abstract]).
  **m = 43: discriminant module (ℤ[ω]/π⁵)⁴², det 3²¹⁰.** Then (MW, form/9) =: Λ is integral, even, with
  Λ* = π⁻¹Λ: **an even 3-modular lattice of rank 84 with det 3⁴²** [heur]. The height bound gives only min Λ ≥ 2.
- Identification [sketch]: Λ carries commuting actions of ℤ[ζ₄₃] (t ↦ ζt) and ℤ[ω], and a semilinear Frobenius of order
  42 generating Gal(ℚ(ζ₁₂₉)/ℚ(ω)). Lattices for the crossed-product order (hereditary, ramified only above 43) in
  K = ℚ(ζ₁₂₉) are the ideals 𝔓₁^a 𝔓₂^b up to ℚ(ω)-scalars, so as a Hermitian ℤ[ζ₁₂₉]-lattice Λ ≅ (𝔓^a, Tr(α x ȳ)) with
  α totally positive, α 𝔓^a 𝔓̄^a 𝔇 = (√−3): **one of the 44 lattices of §4.1, all with min ≤ 10.** Which one (the value
  of a mod 42 and the unit class) was not determined. Conditional on the crystal bookkeeping and this sketch,
  min MW(y² = x³ − x + t⁴³) ≤ 90 and Λ is not extremal.

## 3. Tensor products (controls)

### 3.1 Over ℤ[ω]: K12 ⊗ M7 [comp]
`scripts/r84lit_tensor.py 40 1 800` → `results/r84lit_tensor_K12xM7_gram.json`.
- K12 from the hexacode (ℤ[ω]⁶ mod 2, h = ½Σ x ȳ): det 3⁶, 756 minimal vectors of norm 4, no roots [comp].
- Hermitian unimodular ℤ[ω]-lattices of rank 7: a random walk of 2-neighbours from ℤ[ω]⁷ (800 steps; an earlier run
  3000 steps) meets only two root counts of the trace lattice, 42 (A₂⁷) and 6 (A₂ ⊥ K12 type). **No root-free class
  was met**: the extremal 3-modular lattice of rank 14 (Aut = G₂(3) × 2 [mem]) does not appear, consistent with it not
  being a ℤ[ω]-lattice. Not a proof of completeness.
- K12 ⊗_{ℤ[ω]} M7 (M7 with 6 roots): rank 84, even, det 3⁴², 3G⁻¹ integral and even; explicit split vector of norm 4;
  no vectors of norm 2 (enumeration). **min = 4, min·min\* = 16/3.**

### 3.2 Ceiling of tensor constructions [proof from split vectors + extremal bounds]
A split vector x ⊗ y gives min(L ⊗_O M) ≤ min(L)·hmin(M) (trace norm of L times Hermitian norm of M).
- ℤ[ω], both factors Hermitian unimodular, ranks (6, 7): ≤ 4·1 = 4 with the rank-7 classes found (8 would need a
  root-free rank-7 class). (3, 14): ≤ 2·3 = 6. (2, 21): ≤ 2·4 = 8. (14, 3) = orthogonal sum of three rank-28 lattices: ≤ 6.
- Over ℤ: K12 ⊗ ℤ⁷, Q₁₄ ⊗ ℤ⁶, (rank 28, min 6) ⊗ ℤ³ are orthogonal sums (min 4, 4, 6). A₂ ⊗_ℤ U₄₂ with U₄₂ odd
  unimodular of min 4 [mem: such lattices exist in rank 42] is 3-modular of rank 84 with min exactly 8 by Kitaoka's
  theorem (rank ≤ 43 ⇒ E-type). Not built.
- **No tensor product of this kind exceeds min 8 (product 21.3).** The project skill's "K12 ⊗ G₂(3) gives min 8" could
  not be reproduced over ℤ[ω] (it may refer to another coefficient ring); over other imaginary quadratic orders
  (ℤ[√−2], ℤ[(1+√−11)/2]) nothing was built.

### 3.3 Construction A [proof / mem]
- ℤ[ω]-construction from a Hermitian self-dual GF(4)-code of length 42 (x mod 2 ∈ C, h = ½Σ x ȳ): Hermitian unimodular,
  3-modular of rank 84, **min ≤ 4** (vectors 2e_i) whatever the code. K12⁷ (hexacode⁷) is the trivial instance.
- Ternary codes: reduction mod √−3 needs a self-dual ternary code of length 42, which does not exist (42 ≢ 0 mod 4).
  Length-84 ternary self-dual codes exist (extended QR code for p = 83: 3 is a square mod 83 and 83 ≡ 3 mod 4; Pless
  symmetry code for q = 41), but they give unimodular lattices (min ≤ 3 from 3e_i/√3), not 3-modular ones. Not built.

## 4. Cyclotomic ideal lattices, φ(m) = 84: m = 129, 147, 172, 196 (258, 294 give the same fields)

### 4.1 m = 129, 147 (3 ramified) [comp]
`scripts/r84lit_ideal129.py`. (3) = P², P = (√−3) is the only ideal of norm 3⁴² dividing 3, so α J J̄ 𝔇 = (√−3) and
every such lattice is 3-modular, even (K/K⁺ unramified at finite primes), det 3⁴² — all checked exactly per lattice.
Ideals: J = 𝔓^a, 𝔓 a prime above 43 (resp. 7), a = 0, …, 21 (a ↦ −a is complex conjugation); a = 0 is the principal
class. Forms: totally positive units modulo squares from the real cyclotomic units: 2 classes for each m
(sign rank 41 of 42); with h(K⁺) = 1 (§4.3) the cyclotomic units are all units [mem: Sinnott's index formula for
two ramified primes]. So 44 lattices per field.
- **m = 129**: BKZ-30 scan (`r84lit_ideal129_m129_scan30.json`) kills 30 lattices (min ≤ 4, 6, 8); the 14 with
  a ≡ 0, 5 mod 7 survive BKZ-30 (bounds 10–18) and fall under BKZ-50 (`…_strong.json`):
  **min ≤ 10 for a ≡ 0 mod 7, ≤ 8 for a ≡ ±2, ≤ 6 for a ≡ ±3, ≤ 4 for a ≡ ±1 mod 7.** Best: min·min\* ≤ 33.33.
  (BKZ-30 alone returns norms 14–18 on these lattices; it is not a test.)
- **m = 147**: all 44 lattices have min ≤ 4 (expected: 49 | m makes the trace form split over ℚ(ζ₂₁)).

### 4.2 m = 172, 196 (3 unramified) [comp]
`scripts/r84lit_ideal.py 172 8 50`, `… 196 8 50`. 3 has two primes P₁, P₂ of degree 42, each stable under complex
conjugation (inert in K/K⁺), so α 𝔇 = P_i gives det 3⁴² lattices with L*/L ≅ F₃⁴² that are not 3-modular by a field
element. P_i comes from a principal prime of K⁺ (bnfisprincipal). Principal class J = O only.
- m = 172: 2³ unit classes for each P_i, 16 lattices, all run: min L ≤ 8 and min(√3 L*) ≤ 8, product ≤ 21.33.
- m = 196: 2 unit classes for each P_i, 4 lattices: min L ≤ 4, product ≤ 5.33.

### 4.3 Class groups of the real subfields (timing test) [comp, GRH-conditional]
`scripts/r84lit_bnf_kplus.py m` (PARI bnfinit, flag 1, not certified):

| m | 129 | 147 | 172 | 196 |
|---|---|---|---|---|
| bnfinit(K⁺), degree 42 | 11.2 s | 5.1 s | 17.5 s | 9.3 s |
| Cl(K⁺) | trivial | trivial | trivial | trivial |
| primes over 3 in K⁺ | one, e = 2, f = 21, principal | same | two, f = 21, principal | same |

bnfinit on the degree-84 fields was not attempted (another agent's question).

## 5. Not done / open
- The characteristic-2 lattice MW(y² + y = x³ + t⁴³) (predicted γ = 7.13) and the characteristic-3 lattice were not
  built; §2.3 is heuristic and the identification with a specific 𝔓^a is open.
- Non-principal, non-ambiguous ideal classes of ℚ(ζ₁₂₉), ℚ(ζ₁₄₇); all classes of ℚ(ζ₁₇₂), ℚ(ζ₁₉₆) beyond the
  principal one.
- No lower bounds on minima (all BKZ numbers are upper bounds); min L* of MW84 is only bounded above.
- Rank-7 Hermitian unimodular ℤ[ω]-lattices: completeness of the two classes found not proved (no mass computation).
- A₂ ⊗ U₄₂ and GF(4)-code lattices not built. Tensor products over ℤ[√−2], ℤ[(1+√−11)/2] not built.
- Sources not accessible: Nebe–Sloane catalogue pages, Jürgens's thesis, Feit 1978, Dummigan 1995, Shimada's papers,
  Cohn's LP table.

## 6. Reproduction
```
python3 scripts/r84lit_theta.py                    # extremal theta series, mod-2L test (seconds)
python3 scripts/r84lit_artin.py                    # crystal bookkeeping, all characteristics (seconds)
python3 scripts/r84lit_mw84_build.py 257           # MW84 Gram matrix (4.5 min; NORTON=1 adds 13 min, inconclusive)
python3 scripts/r84lit_mw84_dual.py 50 56 64       # min 16, dual vector (8 min)
python3 scripts/r84lit_tensor.py 40 1 800          # K12 (x) M7 (1 min)
python3 scripts/r84lit_ideal129.py 129 30 4        # BKZ-30 scan (8 min); output name: set TAG=_scan30
KEEP=12 ESC=60 TAG=_strong python3 scripts/r84lit_ideal129.py 129 50 4 0,5,7,12,14,19,21    # (5 min)
KEEP=12 ESC=60 python3 scripts/r84lit_ideal129.py 147 50 4                                  # (5 min)
python3 scripts/r84lit_ideal.py 172 8 50 ; python3 scripts/r84lit_ideal.py 196 8 50          # (about 10 min)
for m in 129 147 172 196; do timeout 600 python3 scripts/r84lit_bnf_kplus.py $m; done       # (1 min)
```
BKZ results depend on the block schedule (BKZ-50 and BKZ-56 returned 18 on MW84 in one run, 16 in another); the
stored vectors are exact.
