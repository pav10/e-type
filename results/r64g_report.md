# Rank 64: group-invariant lattices and min(L)·min(L*) (agent r64g, 25 Dec 2026)

Target: an even lattice of rank 64 with min(L)·min(L*) > 64. Cheapest is the extremal 5-modular lattice (5; 32; 18, 18):
det 5³², min 18, product 64.8. **No witness found. No lattice with product ≥ 58 was found, so no candidate file was written.**

Code: gap/r64g_deg64.g, gap/r64g_filter.g, gap/r64g_cp.g (unused, see §2), gap/r64g_base.g, gap/r64g_base2.g, gap/r64g_base3.g,
gap/r64g_u42.g, gap/r64g_m12.g, gap/r64g_local.g; scripts/r64g_tensor.py, r64g_prep.py, r64g_kron.py, r64g_single.py,
r64g_bound.py, r64g_family.py, r64g_det5.py. Data: results/r64g_deg64_screen.txt, r64g_bound_{d,e,g,h,u,m}.json,
r64g_family_{a,b,c,i,j}.json, r64g_det5_a.json. Lattice caches (Gram matrices, generators, local classes) are in
scratchpad agentR/lat.

## 1. Character-table screen (computed)

`gap/r64g_deg64.g` (copy of r80g_deg80.g with N = 64) covers every library table of order ≤ 10¹³. It found **3781** irreducible
characters with χ(1)·[ℚ(χ):ℚ]·m = 64. `gap/r64g_filter.g` filters them by the automorphism types allowed for (5; 32; 18, 18).
I recomputed those types with scripts/aut_types.py; they agree with results/aut_types64.md §6:
q ∈ {2, 3, 5, 7, 11, 17}; 5-(11,20), (12,16), (13,12), (14,8), (16,0); 7-(10,4); 11-(6,4); 17-(4,0). **844 characters survive.**
Table: results/r64g_deg64_screen.txt.

- Most survivors are 2- and 3-local subgroups of sporadic groups (2^{1+8}…, 3^{1+4}…, SuzN2, Fi22N2, …). The nearly simple
  ones are U4(2) (64, rational), 2.M12 (32, quaternionic), 2.L2(17).2 (16 over ℚ(√3), m = 2), 2.A6.2₂ (8 over ℚ(ζ₂₀)⁺, m = 2),
  2.U4(2).2, (A6×A5):2 / 2.(A6×A5).2 (64), 2.(A5×A5).4, (2.A5×A5):2, 2.HS.2N5, (2×A6).2² and 3×M11.
- The screen does **not** contain isotypic modules k·θ with k larger than the Schur index (e.g. 4·St of L2(16), 4·16 of L2(17),
  the SL2(17) modules 2·W), and it does not contain central products, because those are not library tables.
- With 17 acting fixed-point-freely (type 17-(4,0)), the only modules of L2(16) are 4·St. The modules of L2(17) are 4·θ₃ and
  θ₃ + (θ₉-orbit). For SL2(17) they are sums of two of the rational 32-dimensional modules W₈ (8 + 8′, End a quaternion algebra
  D₁₇ over ℚ(√17)) and W₁₆ (faithful rational 16, End (−1,−3)_ℚ). Sp4(4) has no character of degree 64.

## 2. The central products SL2(5) ∘ SL2(17) and 2.A6 ∘ SL2(17): construction (proved)

The group has elements of order 17 and 5 acting fixed-point-freely, and its centre gives 5-modular structure through √5.
Its faithful 64-dimensional rational modules are exactly:
- a = 2⊗8, End F = ℚ(√5, √17);
- b = 2⊗16, End ℚ(√5);
- c = 4⊗8, End ℚ(√17);
- d = 4⊗16, End ℚ.

Every other faithful rational irreducible has dimension > 64 (from the character table of the group, computed in GAP).
All four pass the type filter (gap/r64g_cp.g run, filter in /tmp/…/cp.g).

**No permutation module realises them with odd multiplicity.** A subgroup containing an element of order 17 has no fixed
vectors, and a subgroup without one cannot separate the Galois conjugates. So they are built as
W′ = ker(i₁⊗1 − 1⊗i₂) ∩ ker(j₁⊗j₂ − 3) inside W₁⊗W₂ (scripts/r64g_tensor.py):
- W₁ is the SL2(17) base lattice of rank 32 and W₂ the SL2(5) base lattice of rank 8 (gap/r64g_base.g).
- i_k, j_k ∈ End(W_k) are found by short-vector search with i² = −1, j² = −3 and ij = −ji.
- All four End algebras contain (−1,−3)_ℚ, so W′ is the image of a primitive idempotent of End(W₁⊗W₂) = M₄(Z₁Z₂).

The construction is checked: dim W′ = 64; the generators are integral and preserve the form; dim End_G(W′) = 4, 2, 2, 1
(spinning commutant). The same construction with 2.A6 = SL2(9) (gap/r64g_base3.g, two rational 4-dimensional characters) gives
modules g, h (4⊗16) and i, j (4⊗8). Since 2.A6 ⊃ 2.A5 and the 4-dimensional character restricts irreducibly, g, h ⊂ d and
i, j ⊂ c as sets of lattices. Also built: L2(17) × A5 with 16⊗4 (e, End ℚ), and U4(2) = PSp4(3) with its rational 64 (u,
the Steinberg character, End ℚ).

## 3. Classification (proved, modulo GAP's MeatAxe)

gap/r64g_local.g runs a breadth-first search over maximal G-sublattices at p ∈ {2, 3, 5, 17}:
- Lattices are normalised by p and, for End = F > ℚ, by generators π of the primes of F over p (scripts/r64g_prep.py:
  bnfinit, class number 1 for ℚ(√5), ℚ(√17) and ℚ(√5, √17)).
- Every lattice found is tested for O_F-stability; all were O_F-modules.
- Every search closed.
- Global classes = tuples of local classes. This uses End = ℚ (isomorphic ⇔ scalar multiple), or class number 1 for F.

| module | reductions (dim, splitting degree, mult) | local classes at 2, 3, 5, 17 | global classes |
|---|---|---|---|
| a 2⊗8 | 2: 32+32; 3: 32+32; 5: 32²; 17: 32² | 1, 1, 1, 1 | **1** (up to F*) |
| b 2⊗16 | 2: 64; 3: 32+32; 5: 32²; 17: 8+56 | 1, 2, 1, 2 | 4 |
| c 4⊗8 | 2: 32+32; 3: 32+32; 5: 64; 17: 32² | 1, 2, 1, 1 | 2 |
| d 4⊗16 | 2: 64; 3: 32+32; 5: 64; 17: 8+56 | 1, 2, 1, 2 | 4 |
| g, h (2.A6) | as d | as d | 4 each |
| i, j (2.A6) | as c | as c | 2 each |
| e L2(17)×A5 | 2, 3 irreducible; 5: 16+48; 17: 20+44 | 1, 1, 2, 2 | 4 |
| u U4(2) | 2: 64; 3: 5+10+10+14+25; 5: 6+58 | 1, 18, 2 | 36 |

## 4. Bounds for min·min* over every class and every invariant form

All bounds below are products of the norms of explicit lattice vectors (BKZ in fpylll, norms recomputed from integer forms),
so each one is a rigorous upper bound.
- **End = ℚ:** the form is unique up to scale, so there is one number per class (scripts/r64g_bound.py).
- **End = F:** the forms are Tr(a·h) with a ≫ 0. I used the pooled bound over a fundamental domain of
  ℝ^{e−1}/2·Log(O_F*) (scripts/r64g_family.py). With h_i the components of the form at the real places,
  P(a) ≤ min_v Σ a_i h_i(v) · min_w Σ h_i(w)/a_i for vectors v ∈ X, w ∈ X^#. These are evaluated on a grid and multiplied by the
  continuity factor max s/min s ≤ exp(cell width), which comes from the lemma P(as) ≤ (max s/min s)·P(a).
- Spot check: at a = ω + 2 for c, the pooled formula reproduces the direct BKZ value (72 · 36/102 = 25.41) exactly.

| module | End | classes | samples / grid | **bound on min·min* (all classes, all forms)** | det 5³² possible? |
|---|---|---|---|---|---|
| a SL2(5)∘SL2(17), 2⊗8 | ℚ(√5,√17), 3 parameters | 1 | 6³ / 120³ (cell factor 1.083) | **51.89** (grid maximum 47.91; an earlier run with 5³ / 60³ gave 55.02) | yes, see below |
| b 2⊗16 | ℚ(√5) | 4 | 12 / 400 | **29.70** | no |
| c 4⊗8 | ℚ(√17) | 2 | 12 / 400 | **48.27** | no |
| d 4⊗16 | ℚ | 4 | – | **28.71** (26.35, 26.35, 26.35, 28.71) | no |
| g, h 2.A6∘SL2(17), 4⊗16 | ℚ | 4 | – | **26.35** (also ≤ d) | no |
| i, j 2.A6∘SL2(17), 4⊗8 | ℚ(√17) | 2 | 12 / 400 | **48.27** (also ≤ c) | no |
| e L2(17)×A5, 16⊗4 | ℚ | 4 | – | **9.04** | no |
| u U4(2), Steinberg 64 | ℚ | 36 | – | **21.33** | no |

**Determinants.** det(X, Tr(a h)) = det(X, Tr h)·N(a)^{64/e}.
- b: the 3-part (3³² or 3⁹⁶) and the 17-part (17⁸ or 17¹²⁰) cannot be removed, because 3 and 17 are inert in ℚ(√5).
- c, i, j: 5 ∤ det, and 5 is inert in ℚ(√17).
- d, e, g, h, u: the form is unique, and the class determinants (listed in the JSON files) are never 5³².
- **a: the only module with det-5³² members.** scripts/r64g_det5.py, results/r64g_det5_a.json. Totally positive units are
  squares here, so up to isometry there is exactly one member: a = u/(π₂π₃π₁₇) for one choice of the primes over 2 and 3.
  It is even, has det 5³², and 5·L* ⊂ L (discriminant exponent 5), so it lies in the 5-modular genus. BKZ finds a vector of norm
  12 and a dual vector of norm 12/5, so **min ≤ 12 < 18** and the product is ≤ 28.8. More generally, any det-5³² member of a
  has min² /5 ≤ 51.89, hence min ≤ 16.
- **Conclusion:** no lattice invariant under SL2(5)∘SL2(17) (in any of its faithful 64-dimensional modules), 2.A6∘SL2(17),
  L2(17)×A5 or U4(2) is extremal 5-modular. More generally none has min·min* > 51.9, whatever the form.

## 5. Proved vs computed

- **Proved:**
  - the type filter (aut_types tests);
  - the list of faithful 64-dimensional rational modules of SL2(5)∘SL2(17) (character table);
  - the constructions and their End algebras;
  - the classifications. These assume GAP's MeatAxe and PARI's bnfinit; bnfinit's class number is GRH-conditional for the
    quartic field, but its units and principal generators were checked by use;
  - every bound in the table. Each is an upper bound from explicit vectors plus the continuity lemma; float rounding of the
    h_i components is ~1e−10.
- **Computed, not proved:**
  - the screen's Schur-index status "POSSIBLE" entries (no lattices built);
  - the 2.M12 numbers below.

**2.M12 (32, quaternionic, End B over ℚ, form unique up to scale): partial.**
- Reductions: at 2, (32 over F₄)²; at 3, (6 + 6′ + 10 + 10′)²; at 5 and 11, 32² with the 32 absolutely irreducible.
- At 5 and 11 there is therefore one local class up to (End)^×. The breadth-first search counts lattices only up to scalars,
  so it does not terminate there (tree).
- At 3 the search is incomplete (more than 300 lattices).
- Of 80 lattices (2 classes at 2 × 40 lattices at 3), all have product ≤ 36.0 (results/r64g_bound_m.json; partial, not a bound
  for the module).

## 6. Not done

- Isotypic modules with matrix endomorphism algebras. These are 4·St of L2(16); 4·θ₃ and θ₃ + θ₉-orbit of L2(17); the SL2(17)
  modules W₈⊕W₈, W₁₆⊕W₁₆, W₈⊕W₁₆ (End M₂(D₁₇), M₂(B), D₁₇ × B); and 2.L2(17).2 (16 over ℚ(√3), quaternionic, a subfamily of
  W₁₆⊕W₁₆). For these the forms are positive Hermitian matrices of size 2–4 over (quaternion) algebras, families of dimension
  up to 11, and the r92-style sandwich bound with E-type glue costs a factor p. These are the natural homes of an order-17
  structure and remain open.
- Quaternionic irreducibles with split primes dividing |G|: 2.M12 (completion needs normalisation by B_p^×), 2.A6.2₂
  (8 over ℚ(ζ₂₀)⁺, which contains √5), 2.HS.2N5, (2×A6).2².
- The remaining 2-/3-local survivors of the screen.
