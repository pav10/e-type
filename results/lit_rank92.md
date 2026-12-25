# Rank 92: literature, MW92 and its dual, cyclotomic screen (25 Dec 2026)

Goal: an even lattice L of rank 92 with min(L)·min(L*) ≥ 92. Labels: **[src]** read in source, **[proof]** own proof,
**[comp]** own computation (exact unless stated), **[mem]** from memory, not verified.

## 0. Summary

| lattice | rank | min L | det | min L* | product min L·min L* |
|---|---|---|---|---|---|
| MW92 (Shioda, p = 47) | 92 | 16 | 47^14 | ∈ [80/47, 246/47] = [1.70, 5.23] | **∈ [27.2, 83.7] < 92** |
| extremal even unimodular (Sakamoto) | 88 | 8 | 1 | 8 | 64 < 88 |
| η(P48q) (record in Chen's citation of SPLAG) | 96 | ? | ? | ? | unknown (= γ(L)·γ(L*), γ(L) = 8.48; γ(L*) not known) |
| cyclotomic ideal lattices O_K, φ(m) = 92 | 92 | – | – | – | < 92 near the balanced form (rigorous); rest open |

**MW92 is not a witness** (product ≤ 83.745 < 92, short by at least 8.26). This is certain once L is identified with the
span of the polynomial sections, which is proved below (D irreducible).

## 1. MW92

### 1.1 Construction and verified invariants
- Curve: E : y² = x³ + t⁴⁸ + 1 over K = F_{47²}(t) (Shioda's family y² = x³ + 1 + t^{p+1}, p ≡ 5 mod 6, p = 47).
  Formula used in `scripts/density_scan.py`: rank 2p − 2 = 92, min (p+1)/3 = 16, det p^{(p−5)/3} = 47^14 **[mem]**
  (source: Shioda, Amer. J. Math. 113 (1991) "Mordell–Weil lattices and sphere packings", cited in arXiv:2107.03064;
  the paper itself was not accessible).
- Height: χ = 8, all fibres irreducible (II at the 48 roots of t⁴⁸+1, smooth at ∞), so ⟨P,P⟩ = 16 + 2(P·O),
  ⟨P,Q⟩ = 8 + P·O + Q·O − P·Q; Shioda's bound ĥ ≥ deg Δ/6 = 16 on the narrow lattice, which is all of E(K) here
  **[src: arXiv:2107.03064, Thm 3.6]**.
- Polynomial sections **[proof]**: for (ℓ₁; ℓ₂) the rows of A ∈ U₂(F_{47²}) (conjugation = 47th power),
  ℓ₁⁴⁸ + ℓ₂⁴⁸ = t⁴⁸ + s⁴⁸ (because ℓ^{48} = ℓ·ℓ^{(47)} and A is unitary), so x = λℓ₁¹⁶ (λ³ = −1), y = ±ℓ₂²⁴ is a
  section of height 16.
- `scripts/r92lit_mw92_build.py` **[comp]**: 200 such sections span a lattice L′ of rank 92, even, det = 47^14 exactly,
  LLL diagonal min 16; Smith form: L′*/L′ ≅ (ℤ/47)^14. Gram in `results/r92lit_mw92_gram.json`.
- `scripts/r92lit_mw92_overlattice.py` **[comp + proof]**: L′ ⊂ L ⊂ L′*, and L/L′ would be an isotropic subspace of
  D = L′*/L′ ≅ F₄₇^14 invariant under all automorphisms of E/K. The action on D of three random unitary substitutions
  and x ↦ ωx is irreducible (Norton's criterion: random algebra element with 2-dim kernel, every kernel vector and a
  dual-kernel vector spin to F₄₇^14). Hence **L = L′, det MW92 = 47^14, min MW92 = 16** (min ≥ 16 by Shioda, = 16 by the
  explicit sections). This confirms the formula used in density_scan.py; γ(MW92) = 16/47^{14/92} = 8.906.
- **47-elementary of level 47**: L even, 47L* ⊂ L, L*/L ≅ (ℤ/47)^14 **[comp]**; dual norms lie in (2/47)ℤ
  (47G⁻¹ is even) **[comp]**.
- Automorphisms **[proof]**: U₂(F_{47²}) acts by (t,s) ↦ (t,s)B (f = t⁴⁸+s⁴⁸ is invariant); −I acts trivially, so the
  simple group PSL₂(47) ≅ PSU₂(47) acts faithfully (nontrivially, hence faithfully). With x ↦ ωx and −1, L is a ℤ[ω]-lattice
  of rank 46 with PSL₂(47) symmetry; also the semilinear Frobenius of F_{47²}/F₄₇. Full Aut(L) not computed; kissing
  number not computed.

### 1.2 The dual: theory (own proof, modulo standard facts)
Standard facts used [mem, standard: Shioda/Ulmer/Elkies]: E(K) = Hom(J, E₀)^G for C : w⁶ = t⁴⁸ + 1, J = Jac C,
E₀ : y² = x³ + 1, G = μ₆ acting on both; ĥ(P) = deg φ_P / 3; J is superspecial (C is a quotient of the Hermitian curve
over F_{47²}, Frobenius over F_{47²} is −47, so F = −V) **[proof]**, hence M = Hom(J,E₀) is a unimodular Hermitian
O-lattice, O = End E₀ a maximal order in B_{47,∞} [mem: Ibukiyama–Katsura–Oort].

Argument **[proof]**:
1. L = M ∩ V^G is primitive, so L* = proj_G(M*). At 47 the projection is the integral idempotent, and the ℤ-dual of M
   (trace form) is P⁻¹M = π⁻¹M, π the 47-Frobenius of E₀, π² = −47. So L* ⊗ ℤ₄₇ = (π⁻¹M)^G ⊗ ℤ₄₇.
2. π[ζ] = [ζ⁻¹]π (47 ≡ −1 mod 6), so π⁻¹g is G-invariant iff g is invariant for the twisted action ζ ↦ ([ζ⁻¹], ζ_C):
   (π⁻¹M)^G = π⁻¹N with N = M^{G′} ≅ E′(K), E′ : y² = x³ + (t⁴⁸+1)⁵ (the conjugate sextic twist).
3. At ℓ ≠ 47, L*_ℓ = L_ℓ (det is a power of 47) and π⁻¹N_ℓ = L_ℓ. Hence **L* = π⁻¹N globally, i.e. √47·L* ≅ E′(K)**.
4. E′ has χ′ = 40, 48 fibres II* (trivial component groups) and is smooth at ∞, so ĥ′ = 80 + 2(P·O) ≥ 80 on all of E′(K).
   Hence **min L* = min E′(K)/47 ≥ 80/47 = 1.702**, and min L* = 80/47 iff E′ has a polynomial section
   (deg x ≤ 80, deg y ≤ 120). Consistency **[comp]**: 47G⁻¹ is even with det 47^78 = det E′(K) predicted by step 3.

### 1.3 The dual: explicit short vector
`scripts/r92lit_mw92_dual.py` **[comp]**: BKZ (fpylll, block 40) on 47G⁻¹, every vector re-checked with exact integer
arithmetic: a dual vector with 47|v|² = 246, i.e. **|v|² = 246/47 = 5.234**; next ones 266, 286, 290, … /47.
Stored in `results/r92lit_mw92_dual.json`. BKZ-20/30/40 gave 390/276/246, still decreasing, so the true minimum is
probably well below (Gaussian heuristic for L* ≈ 3.2) **[comp, heuristic]**.

**Conclusion:** 16·80/47 = 27.23 ≤ min L·min L* ≤ 16·246/47 = 83.745 < 92 (deficit ≥ 8.26). The upper bound needs no
theory beyond L = L′ (proved above). The lower bound uses §1.2. In density terms, min L* ≥ 5.75 would have meant
γ(L*) ≥ 10.33, far above every known rank-92 lattice; the explicit vector already gives γ(L*) ≤ 9.40.

Comparison with MW128 (PLAN §8.10–8.21): there L* ⊂ L ⊗ ℚ was governed by a degree-2 isogeny φ with φ² = −2 and 2-adic
glue; here the analogue is π with π² = −47, but because of the μ₆-equivariance π⁻¹ maps the *other* twist onto L*, which
is why min L* is controlled by a different elliptic surface (E′) rather than by L itself.

## 2. Other dense lattices in ranks 88–96
- **Rank 88**: arXiv:2609.15633 (R. Sakamoto, "Two extremal even unimodular lattices of rank 88", v1 14 Sep 2026, v2
  27 Sep 2026) **[src]**: two non-isomorphic even unimodular lattices of rank 88 and minimum 8 (extremal: 2⌊88/24⌋+2 = 8),
  Hermitian tensor products over ℚ(√−23) of a rank-4 Hermitian lattice with trace lattice E8 and rank-11 lattices from
  ideals of ℚ(ζ₂₃); min proved by Coulangeon's tensor bound plus enumeration; perfect and eutactic, so extreme.
  Identifier and claim confirmed. Product = 64 < 88; γ = 8 < √88 = 9.38.
- **Rank 92**: MW92 as above (γ 8.906). No other rank-92 entry found. Gross/Tiep SL₂(47)-lattices: see §3.
- **Ranks 87, 89, 91**: Chen (arXiv:1110.1950, Table 8) lists log₂ δ = 40.48, 42.50, 43.95 **[src]**, i.e. γ = 7.6–7.8;
  constructions from codes, min/dual not given. Ranks 88, 90, 94 not listed there.
- **Rank 96**: Chen states the densest known is η(P48q) with centre density 2^52.078 (citing SPLAG p. 16) **[src]**:
  γ = 4·2^{2·52.078/96} = 8.48 < √96 = 9.80. Since min L·min L* = γ(L)·γ(L*), a witness needs γ(L) or γ(L*) ≥ √96, and no
  known rank-96 lattice reaches that; min of η(P48q)* is not known to me. Rank-96 extremal even unimodular (min 10) remains unknown [mem];
  even unimodular min 8 lattices give product 64.
- General: below rank 100 no known lattice has γ ≥ √n (PLAN §8.22), and the Shioda family first reaches γ/√n = 0.958 at
  rank 104 (MW104).

## 3. SL₂(47)/PSL₂(47) lattices (not accessible; memory only)
- Gross, "Group representations and lattices", JAMS 3 (1990); Tiep, "Globally irreducible representations of finite
  groups and integral lattices", Geom. Dedicata 64 (1997); Nebe, "Some cyclo-quaternionic lattices", J. Algebra 199
  (1998). None is on arXiv; journal and RWTH hosts are blocked. From memory **[mem]**: Gross/Tiep's SL₂(p) lattices come
  from the Weil representations of degree (p±1)/2: for p ≡ 3 mod 4 a Hermitian ℤ[(1+√−p)/2]-lattice of rank (p−1)/2
  (ℤ-rank p − 1 = 46 for p = 47) and quaternionic ones from the faithful (p+1)/2 = 24-dimensional representation
  (ℤ-rank 96). Neither has ℤ-rank 92. Nebe's cyclo-quaternionic lattices include P48n; I do not recall a rank-92 member.
- What is certain **[proof]**: MW92 itself carries PSL₂(47) (§1.1), as a ℤ[ω]-lattice of rank 46. Its ℂ-representation
  has degree 46, presumably the cuspidal (p − 1)-dimensional representation (not checked).

## 4. Cyclotomic ideal lattices of degree 92 (`scripts/r92lit_cyclo.py`)
- φ(m) = 92 ⇔ m ∈ {141, 188, 282} **[comp]** (complete search to 2·92²); fields ℚ(ζ₁₄₁) = ℚ(ζ₂₈₂) and ℚ(ζ₁₈₈).
- L_a = (ℤ[ζ_m], Tr(a x ȳ)), a ≫ 0 in K⁺; L_a* has Gram G_a⁻¹ in the dual basis (= a⁻¹𝔇⁻¹).
- a = 1 **[comp, exact]**: m = 141: min L₁ ≤ 92 and min L₁* ≤ 4/141 (L₁ ≅ 3A₂* ⊗ 47A₄₆*, dual (1/3)A₂ ⊗ (1/47)A₄₆),
  product ≤ 368/141 = 2.61. m = 188: L₁ ≅ (94A₄₆*)², min L₁* ≤ 1/47, product ≤ 92/47 = 1.96.
- Neighbourhood bound **[proof]**: with α_k = σ_k(a) and c = geometric mean, if |log α_k − log c| ≤ ρ for all k then
  Tr(a x x̄) ≤ e^ρ c Tr(x x̄) and Tr(a⁻¹ z z̄) ≤ e^ρ c⁻¹ Tr(z z̄), so product ≤ e^{2ρ}·P(1). Hence product < 92 for
  ρ < 1.781 (m = 141) and ρ < 1.925 (m = 188). Since L_a ≅ L_{aεε̄} for units ε, this applies to every a whose class
  modulo {εε̄} has a representative within sup-distance ρ of the constants.
- Not covered: the log-unit lattice of K⁺ (rank 45) has a sup-norm covering radius much larger than 1.8 (rough volume
  estimate: ≳ 6 [heuristic]), so the principal family is **not** rigorously excluded. Random weights **[comp, heuristic]**
  (log-normal, spread σ; LLL plus BKZ-20 upper bounds): largest bound found 6.3 (σ = 1), 50–83 (σ = 2), and 200–800
  (σ = 3). The last numbers are almost certainly weaknesses of reduction on very skewed forms, not real products, but
  they are not evidence either way.
- Remaining: (i) principal a far from balanced (needs a covering of the 45-dim torus or a structural argument);
  (ii) non-principal ideal classes I with (I, Tr(a x ȳ)), a I Ī 𝔇 ⊂ ℤ (h(ℚ(ζ₁₄₁)), h(ℚ(ζ₁₈₈)) > 1 [mem]); the same
  neighbourhood argument applies to each class once one balanced representative is computed, which was not done.

## 5. Not accessible / not done
- Shioda AJM 1991; Schütt–Shioda book; Nebe–Sloane table (math.rwth-aachen.de, blocked); Gross JAMS 1990; Tiep 1997;
  Nebe 1998; Oesterlé's Bourbaki survey. No arXiv hits for "cyclo-quaternionic", "SL_2(47) lattice", or a rank-92
  Mordell–Weil dual.
- Not computed: kissing number and full automorphism group of MW92; exact min L* (would need a polynomial section of
  E′ for 80/47, or a sieve/enumeration in dimension 92); whether a polynomial section of E′ exists.
