# A6: lattice-graph bound (31 Dec 2026)

## Theorem G

**Setting.**
- L is extremal 5-modular, so L is even, det L = 5^32 and 5L^# ⊂ L ⊂ L^#.
- H ≤ Aut(L). V_S is an absolutely irreducible, multiplicity-one rational constituent of V|_H, with invariant form F, which is unique up to scalar.
- V_T is the rest of V. z ∈ ℤH acts as c on V_S and as 0 on V_T.
- c_p = 1 whenever the mod-p reductions of V_S and V_T share no Brauer constituent.
- L_S = L ∩ V_S.

**Facts.**
1. For p ≠ 5, L_p is unimodular. Hence π_S(L)_p = L_{S,p}^#, which gives c·L_{S,p}^# ⊂ L_{S,p}. Also (L^# ∩ V_S)_p = L_{S,p}.
2. At 5 with c_5 = 1, the 5-glue is trivial. Hence M' := L^# ∩ V_S has M'_5 = L_{S,5}^#. From 5L^# ⊂ L we get 5M' ⊂ L_S.
3. min L ≤ min L_S and min L^# ≤ min M'.

**Conclusion.** L_S = (N, λF), where:
- N runs over the H-invariant lattices of V_S. Up to homothety these form a finite list: products of the local lattice graphs at the primes dividing |H|.
- λ ∈ ℚ_{>0} has p-adic valuation in [−v_p(FN), v_p(c) + v_p(FN^{-1})] for p ≠ 5, and in [−v_5(FN), 1 + v_5(FN^{-1})] at 5.
- λF must be even and integral on N, with λ·min_F(N) ≥ 18 and λ·min_F(M') ≥ 18/5.

If no pair (N, λ) passes, the character is impossible.

**Special case.**
- If c_p = 1 at some p ≠ 5, the constituent must have an invariant lattice that is p-modular (self-dual up to scaling).
- When the p-adic lattice graph has no vertex fixed by duality, the character dies with no minimum computation at all.
- Example: the 20-dimensional constituents of (3×U4(2)):2. Mod 2 they have two distinct factors (6 + 14), and every reduction is non-split. A uniserial module with two distinct factors carries no nondegenerate invariant form, so no invariant lattice is self-dual at 2.

## Tools

- `gap/a6_lattice_graph.g`
  - `LGModule`: a ℤG-lattice from a permutation or coset module, by projection and spinning.
  - `PleskenLocal`: BFS through maximal sublattices via the MeatAxe. This finds every homothety class.
  - `GlobalLattices`, `LGExport2`.
- `scripts/a6_lattice_graph.py`: exact minima (pari `qfminim` after LLL, with the witness checked in integers) and the admissible-λ scan.

**Checks.**
- The local class sets are closed under duality.
- Positive control: on W(E6) acting on E6, the pipeline returns E6 (min 2, det 3) and √3·E6^# as admissible.

## Result: (3×U4(2)):2, 48 characters → 8

**Group.** G is the even part of S3 × W(E6). It matches the library table exactly.

**Lattices built.** Invariant lattices were built for irr 3, 4/5, 9, 10–13, 15/16, 17/18, 19/20 and 23/24 (homothety classes per constituent: 1 to 34).

**Kills.**
- 2-adic emptiness (no 2-modular lattice, with c_2 = 1):
  - irr 17/18 (20-dim);
  - irr 19/20 (24-dim);
  - irr 15/16 in the characters where c = 9.
- 3-adic emptiness (no 3-modular lattice, with c_3 = 1): irr 15/16 where c = 4 or 8.
- The minimum conditions fail for every admissible λ:
  - irr 23/24 (30-dim, c = 3);
  - irr 9 (12-dim, c = 12);
  - irr 4/5 (6-dim, c = 9);
  - irr 3 (2-dim, c = 9).
- Every kill was audited against the 2-modular decomposition matrix: c_2 = 1 holds in each case.

**Left: 8 characters** (403, 415, 543, 555, 938, 950, 1078, 1090), each 20 + 15 + 15 + 10 + 2×2.
- The 20 (c = 36) has an admissible lattice with min L_S = min M' = 18.
- The 15s (c = 24) also have admissible lattices.
- The 10 (c = 72) has no multiplicity-one module construction yet, and the 2 occurs twice.

## Overall count

| | before | after |
|---|---|---|
| the 136 without 1-dimensional constituents | 89 | **49** |

**Not yet attempted:**
- (D10×2.(A5×A5).2).2 (30): c_5 = 5, which Theorem G does not handle yet.
- 2^{1+6}_-.2^4.A5 (5): c = 2 on the 32, but no explicit group yet.
- 3^4.A6.D8 (2), 2×2.M12 (1) and 2.(A6×A6).2² (3).

**Subgroup sweep with Theorem Q (`a5_qsub` over the A4 survivors):** finished. It added no kills beyond direct Q.

## Extension to v_5(c) = e > 0, and the D10 family (31 Dec 2026)

**Theorem G′.**
- M' = L^# ∩ V_S contains L_S, and it also contains c·π_S(L^#) = c·L_S^#. Hence M' ⊇ L_S + 5^e·L_S^# at 5.
- min is antitone, so survival needs λ·min_F(N + 5^e·λ^{-1}N^#) ≥ 18/5.
- From 5M' ⊂ L_S: v_5(λ) ≤ 1 + e + v_5(FN^{-1}).
- For e = 0 this is Theorem G. The u42 verdict is unchanged: 40/48.

**The group.**
- (D10×2.(A5×A5).2).2 is realised as the index-2 subgroup of (5:4 on ℚ(ζ5)) × (W(H4)·⟨Galois twist⟩ on the icosian ring), of order 288 000.
- `TransformingPermutationsCharacterTables` matches it with the library table.

**Modules.**
- All 11 constituents (32; 16 ×4; 8 ×6) are built as ℤG-lattices:
  - R8 (icosians) for 67/68;
  - R4⊗R8 for 103/104;
  - index-120 coset modules for 69/70;
  - products of built constituents for 105/106, 26/27 and 107.
- Isotypic parts are cut out by kernels of small class sums.
- Invariant lattices (all homothety classes): 2 for each 8, 4 for each 16, 20 for the 32. Only the 5-adic graph is non-trivial.

**Result: 0 of 30 killed.**
- The witnesses are not marginal:

  | constituent | λ | min L_S | min M' |
  |---|---|---|---|
  | 107 | 3 | 48 | 24 |
  | 16s | 5 | 40 | 4 |
  | 67–70 (5·icosian E8) | 5 | 20 | 4 |
  | 26/27 | 10 | 20 | 20 |

- The single-component bound is structurally too weak here: with c_5 = 5, the 5-glue lets the dual side be large.
- Killing (or building) these needs the coupled 5-adic glue between components.
- That coupling is a finite, explicit problem, because every component's lattice is now known up to the listed classes and scalars.

## D10 family: coupled local gluing (31 Dec 2026) — 30 → 10

**Setting.**
- L ⊇ ⊕ L_i, and the glue Γ = ⊕_p Γ_p ⊂ ⊕ D_i with D_i = L_i^#/L_i.
- Every Γ_p is G-invariant, isotropic, and has Γ_p ∩ D_i = 0 (this is L ∩ V_i = L_i).
- For p ≠ 5: Γ_p is Lagrangian and π_i(Γ_p) = D_{i,p}.
- For p = 5: Γ_5 is elementary (c_5 = 5 kills π_i(Γ)), and Γ⊥/Γ ≅ F_5^32.

**Module data** (from the explicit modules, MeatAxe):
- Mod 2: every constituent is irreducible, with types A = {67, 68, 26, 27}, B = {69, 70}, C = {103, 105}, D = {104, 106}, E = {107}.
- Mod 3: all 11 constituents are irreducible and pairwise distinct.
- Mod 5: there are 8 absolutely irreducible 4-dimensional factors, with duals 3↔4 and 5↔6. Every constituent is multiplicity-free.
- Every admissible L_i is p-modular or unimodular at 2 and 3, so D_{i,p} ∈ {0, L_i^#/pL_i^#}.

**Argument.**
1. **3-adic:** all D_{i,3} = 0. A type unique to component i would have to embed in ⊕_{j≠i} D_j.
2. **2-adic:** D_{26,2} and D_{27,2} are ≅ A for every admissible lattice. So A must also occur in another component's D_2, and the characters with 69/70 (type B) die. That is 16 characters.
3. **5-adic** (necessary, factor level). Write ε_i for the factors of E_i = π_i(Γ) and γ for the factors of Γ. Then:
   - Y_i ⊆ ε_i ⊆ X_i*, where X = factors of D/5D, Y = factors of 5D, and D[5] ≅ (D/5D)^*;
   - ε_i ≤ γ ≤ Σ_{j≠i} ε_j;
   - dim Γ = (Σ dim D_i − 32)/2;
   - Br(L^#/L) = Σ Br(D_i) − γ − γ*, with each factor counted between 0 and 2 times.

   This kills 1566, 1573, 1578 and 1586.

**Checks.** The factor sets agree with the Smith invariants (4|X| = a+b, 4|Y| = b) on all 564 admissible lattices.

**Left (10):** 1564, 1565, 1571, 1572, 1579, 1580, 1585, 1587, 1588, 1593.

**Next.** Module-level 5-adic test: actual submodules E_i between 5D_i and D_i[5], G-maps between them, and isotropy over F_5 (square-class conditions).

Files: `gap/a6_d10_glue5.g`, `scripts/a6_d10_adm.py`, `scripts/a6_d10_glue.py`, `routeA/a6_d10_{mods.g,xy.txt,adm.json}`.

**Overall: the 136 group goes 89 → 49 → 29.**

## D10 family: module-level 5-adic gluing (31 Dec 2026) — 10 → 0

**Exact formulation.** For each component, with L_i = (ℤ^d, λFN):
- W_i = D_i[5] = (L+5L^#)^#/L and V_i = D_i/5D_i;
- the perfect pairing P_i(w, v) = 5·wAvᵀ mod 5;
- μ_i: V_i → W_i, multiplication by 5 (its image is 5D_i);
- the form on W_i, b_i(w, w') = P_i(w, ι w').

The 5-glue Γ ⊂ ⊕W_i exists if and only if there is a G-submodule Γ with:
- Γ ∩ W_i = 0 for every i;
- Γ isotropic;
- μ(Γ^{⊥'}) ⊆ Γ (equivalent to Γ⊥/Γ elementary);
- Σ dim D_i − 2 dim Γ = 32.

Since Γ ∩ W_107 = 0, Γ is the graph of φ ∈ Hom_G(U, W_107) for a submodule U ⊂ ⊕_{j≠107} W_j.

**Search.** Exhaustive: all submodules U (MeatAxe), full Hom bases, every coefficient vector, over every admissible tuple left by the 2- and 3-adic filters (128 or 256 per character).

**Positive control.** L = N ⊗ ℤ² ⊃ N(5) ⊕ N(5), whose glue is the graph of φ with φ² = −1, for 8 cases (67, 26, 106 at several scalings).
- The glue is found every time.
- A wrong target is rejected every time.

**Result: none of the 10 is glueable.**
- Failure stages, e.g. for 1564: no U of the right dimension (80 tuples), U misses 5D_j (32), Hom = 0 (100), and every remaining φ (2 780) is not isotropic.
- The final obstruction is always isotropy, i.e. a square-class condition on the invariant forms over F_5.
- Two independent runs (different MeatAxe randomness) agree.

**The whole D10 family (30 characters) is impossible.**

**Overall: the 136 group goes 89 → 49 → 29 → 19.** What is left:
- (3×U4(2)):2: 8;
- 2^{1+6}_-.2^4.A5: 5;
- 2.(A6×A6).2²: 3;
- 3^4.A6.D8: 2;
- 2×2.M12: 1.

Files: `gap/a6_d10_mod5.g` (test), `gap/a6_d10_mod5_run.g` (driver), `gap/a6_d10_mod5_control.g`, `scripts/a6_d10_mod5_prep.py`, `results/a6_d10_mod5.txt`.

## (3×U4(2)):2 family: coupled 2-/3-adic gluing (31 Dec 2026) — 8 → 0

**The 8 characters.** All are 20 + 15 + 15 + 10 + 2·2, with c = 36, 24, 24, 72, 72. All c are prime to 5, so the glue lives at 2 and 3 only. V_S may be the isotypic 2·irr 3.

**Data.**
- Lattices and the full Brauer layers of D_{i,p} = L_i^#/L_i (p = 2, 3) for irr 10–13, 15, 16, with sign twists applied explicitly (`gap/a6_u42_glue.g`).
- Composition factors are identified with library Brauer characters by their values on p-regular classes.
- Checks: every module reproduces the library decomposition matrix (10 mod 3 = [2, 7], 11 mod 3 = [1, 8], 12 mod 3 = [4, 6], …).

**Test** (`scripts/a6_u42_glue.py`). A Lagrangian Γ_p with Γ_p ∩ D_i = 0 and π_i(Γ_p) = D_i needs, for each type t:
- Σ_i B_i[t] even;
- 2B_i[t] ≤ Σ_j B_j[t].

The 10-dim constituent (irr 7/8) and the 2·irr 3 are unknowns, bounded by v_p(c)·Br(ψ mod p).

**Result: 0 of 8,192 admissible tuples (1 024 per character) is locally glueable.**

The obstruction is plain type uniqueness, present in every admissible lattice:
- irr 10/11:
  - D_2 ⊇ the 8- and 6-dim mod-2 factors;
  - D_3 = the 14-dim mod-3 factor.
- irr 12/13: D_2 ⊇ the 14-dim mod-2 factor.
- irr 15/16: D_3 ⊇ mod-3 factor 5.

None of these factors occurs in any other constituent of these characters. A factor unique to component i cannot lie in a Γ with Γ ∩ D_i = 0 that maps onto D_i.

**The (3×U4(2)):2 family (48 characters) is eliminated.**

**Overall: the 136 group goes 89 → 49 → 29 → 19 → 11.** What is left:
- 2^{1+6}_-.2^4.A5: 5;
- 2.(A6×A6).2²: 3;
- 3^4.A6.D8: 2;
- 2×2.M12: 1.

## 2^{1+6}_-.2^4.A5 (31 Dec 2026) — 5 → 1

**Group.**
- G is built explicitly (`gap/a6_e2_build.g`). E = 2^{1+6}_- = Q8∘D8∘D8 acts on F_3^8.
- Its normaliser N = E.O6^-(2) in GL(8,3) comes from intertwiners for Aut(E).
- The untwisted preimage of 2^4:A5 in N' does **not** match the library table.
- The extension twisted by the Sp4(3) cocycle does. It is the fibre product with Sp4(3) modulo the diagonal centre, as a permutation group of degree 320.

**Modules.**
- Coset modules of index 32 for 46, 47 and 25.
- The faithful 32 (irr 56, the smallest faithful representation) comes from an orbit of 960 pairs.
- Lattice classes: 144 (32), 15 (16s), 10 (10), all from the 2-adic graph; one class each at 3 and 5.
- Glue exponents: c(32) = 2, c(16) = 4, c(10) = c(6) = 32. The rational 6 is irr 2 + 3 or 14 + 15, a Galois pair over ℚ(√5).

**Theorem G.**
- No admissible lattice exists for the 32 (c = 2) or for the 16s (c = 4).
- Best margin over all 218 / 58 integral, even, in-range scalings: min L_S = 40 but min M' = 8/5 < 18/5, a factor of 0.44.
- **4604, 4605, 4610, 4611 are impossible.**

**4612 (2·32, isotypic) remains.**
- End = M_2(ℚ), so there is no glue exponent and Theorem G does not apply.
- No local obstruction at 2: N⊗e1 ⊕ N^#⊗e2 with S = diag(1, 7) (hyperbolic over ℚ_2) is even and 2-adically unimodular.
- At 3 and 5, ψ mod p is irreducible, so L_p = N_p ⊗ M_p.
- It needs a Hermitian-type treatment over M_2(ℚ).

**Overall: the 136 group goes 89 → 49 → 29 → 19 → 11 → 7.** What is left:
- 2.(A6×A6).2²: 3;
- 3^4.A6.D8: 2;
- 2×2.M12: 1;
- 2^{1+6}_-.2^4.A5: 1 (4612).

## 2.(A6×A6).2² (31 Dec 2026): 3 → 2, and 4521 eliminated by local glue

**Group.**
- G is the preimage in Spin(12) of the stabiliser (A6×A6):2² < A12 of a 6|6 partition.
- It is built on the 32-dimensional half-spin module of Cl(12) over F_17 (`gap/a6_a6a6_build.g`). The table matches the library's.
- The faithful rational 32s (irr 24 and 25 = 24⊗ε) each occur once in the coset module of an index-1440 subgroup.

**The characters.**
- 3080 = 2·24 and 4522 = 2·25 are isotypic. Twisting by ε maps one to the other, so they are a single case. Theorem G does not apply.
- 4521 = 24 + 25, with glue exponent c = 5400 = 2³3³5² on each component.

**Theorem G does not kill 4521.** Every one of the 6 lattice classes (local counts 1, 6, 1 at p = 2, 3, 5) admits scalings with min L_S = min M′ = 20.

**Local glue analysis** (`scripts/a6_a6a6_glue.py`, `gap/a6_a6a6_mod3.g`). All steps are exact.

1. **p = 5.** There is one lattice class, so 24 mod 5 and 25 mod 5 are irreducible, and they differ on 5-regular classes. Hence there is no 5-glue. Also D_{i,5} = N/5^kN is homogeneous. Then |L^#/L| = 5³² forces D_{A,5} = (Z/5)³² and D_{B,5} = 0. The dual condition becomes exact: L^#∩V_A = L_A + (L_A^#)_5 must have min ≥ 18/5. This is stronger than G′, and it kills, for example, D = (Z/5)³² with min 20 (min M′ = 4/5).
   - Twisting L by ε swaps 24 and 25, so we may take A = 24.
   - The 25-lattices are the 24-lattices with action ερ.
   - After all this, 1158 configurations remain.
2. **p = 2.** There is one class, so D_{i,2} = N/2^kN. Hom_G(N/4N, N^ε/4N) is cyclic and contains no map that is invertible mod 2. Since a p ≠ 5 glue is the graph of a G-isomorphism D_{A,p} → D_{B,p}, **the 2-adic depth is ≤ 1**.
3. **p = 3.** If D_3 has 32 cyclic factors, then N ⊆ 3N^# locally and D_3/3D_3 ≅ N^#/3N^#, the mod-3 reduction of a lattice class. **None of the six classes reduces mod 3 to an ε-twist of any class.** The untwisted table is the identity, and ε swaps two of the four 8-dimensional factors.
4. **Combining.** All 232 configurations of 2-depth ≤ 1 have 32 cyclic 3-factors and die by step 3. All others have 2-depth ≥ 2 and die by step 2. In particular, the 48 3-unimodular configurations have 2-depth ≥ 3.

**4521 is impossible.**

**136 group: 89 → 49 → 29 → 19 → 11 → 7 → 6.** What is left:
- isotypic: 3080 ~ 4522 (2·32 of 2.(A6×A6).2²) and 4612 (2·32 of 2^{1+6}_-.2^4.A5);
- 3^4.A6.D8: 2;
- 2×2.M12: 1.

The two isotypic families need an M_2(ℚ) treatment. Steps 2 and 3 do not transfer, since there is no ε-twist between equal constituents.

## Isotypic method (1 Jan 2027): 3080 and 4522 eliminated; 4612 partial

**Setting.** χ is rational and absolutely irreducible, the character is 2χ, V = W⊗ℚ², and the forms are F⊗S. For a G-lattice N ⊂ W:
- Λ_in(N, L) = {w : N⊗w ⊆ L};
- Λ_out(N, L) = the least M with L ⊆ N⊗M.

**Theorem I.** For every G-lattice N ⊂ W,

  min L · min L^# ≤ (4/3) · γ′(N)² · [Λ_out(N, L) : Λ_in(N, L)],  where γ′(N)² = min N · min N^#.

*Proof.*
1. N⊗Λ_in ⊆ L gives min L ≤ min N · min Λ_in, using pure tensors.
2. L ⊆ N⊗Λ_out gives L^# ⊇ N^#⊗Λ_out^#, so min L^# ≤ min N^# · min Λ_out^#.
3. By Hermite in dimension 2, min Λ_in · min Λ_out^# ≤ (4/3)·(det Λ_in / det Λ_out)^{1/2} = (4/3)·[Λ_out : Λ_in]. ∎

**Properties of the index.**
- It is form-free and depends only on the class of N.
- It is 1 at every prime p where W_p has one lattice class and N/pN is absolutely irreducible, because then L_p = N_p⊗Λ_p.
- So it is a purely q-local invariant of L_q, where q is the remaining prime.

**Enumeration.**
- Up to GL₂(ℚ_q) we may assume Λ_in(N₀, L) = ℤ_q².
- Every such L contains N₀⊕N₀, and it is reached by a BFS through simple overlattices. Intermediate lattices stay normalised, and each step is a minimal submodule of L/qL (`gap/a6_iso_bfs.g`).
- The target needs min L · min L^# ≥ 18 · 18/5 = 64.8.

**3080 = 2·24 of 2.(A6×A6).2² (and 4522, its ε-twist).**
- q = 3. At 2 and 5 there is one class, and the reductions are absolutely irreducible (MeatAxe).
- The BFS terminates with 82 normalised lattices, with counts 1, 8, 18, 16, 17, 8, 14 by composition length.
- The class γ′² values are 16/3, 16, 16, 16/3, 16, 16.
- max over L of min over c of (4/3)·γ′_c²·spread_c = **64** < 64.8. The worst case is (4/3)·(16/3)·9.
- **3080 and 4522 are impossible.**
- Remark: the bound comes out at exactly n = 64.

**4612 = 2·56 of 2^{1+6}_-.2^4.A5.**
- q = 2, with 144 classes (γ′² from 1 to 16). At 3 and 5 there is one class, and the reductions are absolutely irreducible.
- The BFS does not close within hours: level counts 1, 15, 155, 450, 879, 1017, 1585, 3006, 4897, ...
- Over the ≈ 7 500 lattices processed (all of composition length ≤ 7, part of 8), the bound is ≤ 64/3 ≈ 21.3, a margin of 3×. The spread with respect to N₀ never exceeds 4.
- The committed file `results/a6_iso_4612_spreads_partial.txt` holds the 2 638 lattices of a rerun, with the same maxima.
- **What would close it:** if every normalised L had exponent ≤ 2 over N₀⊕N₀, the spread would be ≤ 4, and the bound ≤ (4/3)·4·4 < 64.8 with no enumeration at all. Proving this needs a lifting-depth lemma for End_G(N₀/2^kN₀). Alternatively, the enumeration could be reduced modulo GL₂(ℤ₂).

**136 group: … → 6 → 4.** What is left: 4612 (bound supported but not proved), 3^4.A6.D8 (2), 2×2.M12 (1).

### 4612: the exponent-2 lemma is false; structure of the 2-adic problem (1 Jan 2027)

Script: `gap/a6_iso_4612_structure.g`; output: `results/a6_iso_4612_structure.txt`.

**The lemma is false.** 62 of the 144 classes Y can be scaled so that N₀ ⊆ Y, Y ⊉ ½N₀ and Y ⊄ ½N₀. Then Y ⊕ N₀ is normalised with exponent 4. So the spread with respect to a *fixed* N₀ is not bounded by 4; for Y ⊕ Y′ it is 2^{d(N₀,Y)+d(N₀,Y′)}.

**Split lattices are harmless.**
- The 2-adic class graph has diameter 3 (distance counts 0:144, 1:10626, 2:9646, 3:320).
- Taking the minimum over all classes in Theorem I, every split lattice Y ⊕ Y′ has bound ≤ 128/3 ≈ 42.7 < 64.8 (using LLL upper bounds for γ′²).
- So the right statement is "some class is close to L", not "N₀ is".

**Non-scalar glue normal form (proved).**
1. Choose a basis of ℚ₂² minimising the glue order [P₁:X₁], where X_i are the slices and P_i the projections. Then the glue φ: P₁/X₁ ≅ P₂/X₂ is induced by no scalar 2^k on any sub-glue. Otherwise e₁ ↦ e₁ + c·e₂ would enlarge the slice.
2. This property passes to sub-glues. So all L arise from a BFS over non-scalar glues, starting from the split lattices with both slices fixed, and the enumeration is complete once a level is empty.
3. **In practice** there are 54 975 non-scalar length-1 glues (out of 57 661 same-type edge pairs; simple types of dimension 1, 4, 4), so this BFS is not feasible.

**Unimodular-slice sandwich (proved, too weak).** L₂ is unimodular, so π_w(L) = L_w^#. Hence A ⊕ B ⊆ L ⊆ A^# ⊕ B^#, where A = L_w and B = L_{w⊥}, with glue ≅ D(A) ≅ D(B).
- Every even integral slice has discriminant exponent ≥ 4.
- Even the best slice types (exponent 4) give a worst bound of 256/3 ≈ 85.3 > 64.8.

**Status.** 4612 stays open. Theorem I plus purely local class data doesn't settle it. What is needed is input that depends on S (the binary form), or a sharper glue estimate than the sandwich.

## A6i: 3^4.A6.D8, i.e. 4707 and 4753 (1 Jan 2027). Both killed.

Character: χ₃₃ or χ₃₄ (degree 60, faithful), plus 2·χ₅. Here χ₅ is the 2-dim rep of D₈ inflated through K = ker χ₅ = 3⁴.A₆. G is built as the affine group 3⁴:CO₄⁻(3) (`gap/a6_3a6_build.g`); its table matches the library. Write W = 2·χ₅, B = L∩W, P = π_W(L), and let A be the 60-part.

1. **Reduction to W.** c = 9, so L_p = A_p ⊥ B_p for p ≠ 3. We have min L ≤ min B and min L^# ≤ min (L^#∩W) = min P^#.
2. **Theorem I for the pair B ⊆ P.** Take N = ℤ² with the D₈ action, or its sublattice D = {x ≡ y mod 2}. In both cases γ′(N)² = 1. The argument (pure tensors plus Hermite in dimension 2) gives min B·min P^# ≤ (4/3)·γ′(N)²·[Λ_out(N,P) : Λ_in(N,B)]. The index is a product of local indices:
   - **p odd, p ≠ 3:** the class is unique, N/pN is abs. irreducible, and B_p = P_p. Index 1.
   - **p = 3:** the index is |H|^{1/2}, where H = P/B. H embeds in (A⊗ℚ₃/A)^K because K acts trivially on W. The elementary divisors of [g−1 : g ∈ gens K] were computed for all 144 3-local classes of each 60 (`gap/a6_3a6_run.g`, `results/a6_3a6_glue3.txt`). **The exponent is always 3**, the group orders ranging over 3⁰, …, 3⁶. Hence H ≅ (N/3N)^a with a ≤ 2, and the index is ≤ 9.
     - Pure O = 3⁴-theory can't give this. Writing f for a weight function on the nonidentity elements of O, the condition Σ_{z∉Y} f(z) = m for all 40 hyperplanes Y forces 27 | m. So the module computation is needed.
   - **p = 2:** BFS over D₈-invariant lattices in ℚ₂⁴ up to GL₂(ℚ₂). It terminates with 8 lattices (`gap/a6_3a6_d8.g`). Min over the two classes of the spread: 1, 2, 1, 4. So s₂ ≤ 4.
3. **Conclusion.** min L·min L^# ≤ (4/3)·4·9 = 48 < 64.8, for every form. **4707 and 4753 are impossible.**

The 136 group is now 4 → 2. Left: 4612 (2·56 of 2^{1+6}_−.2⁴.A₅; open, see A6h) and 2×2.M₁₂ (1).

## A6j: 2×2.M12, i.e. 4660 (1 Jan 2027). Killed.

Character: 20a + 20b + 12a + 12b, with constituents χ₃₁(+χ₃₃), χ₃₂(+χ₃₄), χ₃₅, χ₃₆. G = C₂ × 2.M12, built from the perfect group library (`gap/a6_m12_build.g`); its table matches the library.
- **Theorem G alone** (`gap/a6_m12_run.g`, `results/a6_m12_thmG.json`): 10 classes for each 12, c = 16. It doesn't kill; the survivors have min 32 or 160.
- **Setup** (`gap/a6_m12_glue.g`, `gap/a6_m12_brauer.g`):
  - The central element z₂ is +1 on X = 20a ⊕ 12a and −1 on Y = 20b ⊕ 12b.
  - The X|Y glue has exponent 2, and glue inside X or Y has exponent 8. There is no odd glue.
  - The 10s have field ℚ(√−2), where 5 is inert, so every piece is 5-adically homogeneous. Hence exactly one 12 and one 20 are 5-modular.
  - Mod 2: the 20s have only 10-dim composition factors, and the 12s are 1 + 1 + 10.
- **Case A1: both 5-modular pieces on one side (say X).** L_Y is even with det 2^k, k ≤ 32, so min L_Y ≤ 2γ₃₂ ≤ 9.94 < 18.
- **Case A2: 12a and 20b are 5-modular** (the mirror case is symmetric). L_X has det 2^k·5¹², and Hermite gives min ≤ 17.78 unless k = 32.
  - So k = 32, and L′ = L_X/√2 is integral, 2-unimodular, with min ≥ 9. Hence D(L′_20a) ≅ D(L′_12a) as G-modules.
  - Each layer of this glue has dimension 0 or 10 (only 10-dim factors, rank ≤ 12), and the exponent is ≤ 8. So |D| = 2^h with h ∈ {0, 10, 20, 30}.
  - Hermite on L′_20a (det 2^h, min ≥ 9) needs h ≥ 27.09, so h = 30 and D ≅ (ℤ/8)¹⁰.
  - The 12a class would then need 2-adic elementary divisors (1, 1, 8¹⁰) up to scale. None of the 10 classes of either 12 has this; all relative exponents are 0 or 1.
- **Bounds and certificate.** Hermite bounds are Cohn–Elkies Table 3 (+10⁻⁵). Certificate script: `scripts/a6_m12_kill.py`, output `results/a6_m12_verdict.json`.

**The 136 group is now 2 → 1. Only 4612 is left** (2·56 of 2^{1+6}_−.2⁴.A₅, open; see A6h).

### 4612: uniform conductor bound (1 Jan 2027)

Scripts: `scripts/a6_iso_4612_conductor.py`, `scripts/a6_iso_4612_gamma.py` (classes exported by `gap/a6_iso_4612_export.g` to `routeA/a6_iso_4612_classes.json.gz`). Outputs: `results/a6_iso_4612_conductor.txt`, `results/a6_iso_4612_gamma.json`.

- **Correction.** 4612 is 2·χ₅₆ with χ₅₆ of degree 32, not 56. The 5-adic determinant gives v₅(det S) − 2a = 1, which is not a contradiction.
- **Lemma (proved).** Let Γ = image of ℤ₂G in End(N_c), and suppose 2^m·End(N_c) ⊆ Γ. Then for every G-lattice L, glued or not, L ⊇ 2^m·End(N_c)·L = 2^m N_c ⊗ Λ_out. Hence Λ_in ⊇ 2^m Λ_out and spread_c(L) ≤ 4^m. This is uniform and needs no enumeration.
- **Computed m_c.** Four classes were computed; the other two γ′² = 2 classes (60, 62) were not, because each takes about 8 minutes.

  | class | γ′² | m_c |
  |---|---|---|
  | 50 | 1 | 3 |
  | 28 | 2 | 3 |
  | 35 | 2 | 3 |
  | 1 | 4 | 2 |

  The γ′² distribution over the 144 classes is unchanged: 1:1, 2:4, 4:25, 6:20, 8:42, 9:10, 12:20, 16:22.
- **Resulting bound:** min L·min L^# ≤ (4/3)·γ′²·4^m = 85.3 (class 50 or class 1) against the 64.8 needed. That is one power of 2 short.
- **What would close it.** It is enough to exclude the extreme case Λ_in(N₅₀, L) = 8·Λ_out(N₅₀, L), i.e. spread exactly 64 at class 50. Every other spread at class 50 is ≤ 32, giving a bound ≤ 42.7. This is a finite question about Γ-submodules of (N₅₀/8N₅₀)² that generate over End(N₅₀) and contain no 4·(N₅₀ ⊗ w̄). The same question at class 1 (excluding spread 16) would also suffice.

### 4612 killed (1 Jan 2027): spread ≤ 16 at class 50

Scripts: `scripts/a6_iso_4612_layers.py`, `gap/a6_iso_4612_n2subs.g`, `scripts/a6_iso_4612_exclude.py`. Outputs: `results/a6_iso_4612_verdict.json`, `routeA/a6_iso_4612_n2subs.txt`.

Setup: N = N₅₀, the unique class with γ′(N)² = 1 exactly (min N = 491520, min N^# = 1/491520). Γ is the image of ℤ₂G in R = End(N) ≅ M₃₂(ℤ₂), and T_j = {y ∈ R : 2^j y ∈ Γ}. Their reductions mod 2 have dimensions 404, 632, 984, 1024 for j = 0, 1, 2, 3. In particular T̄₃ = R̄, so 8R ⊆ Γ.

**Lemma.** Every G-lattice L in W⊗ℚ₂² has Λ_in(N, L) ⊇ 4·Λ_out(N, L).

**Proof.**
1. Normalise Λ_out = ℤ₂² and put M̃ = N⊗ℤ₂². Then RL = M̃ and 8M̃ ⊆ L. Also 4T₂ ⊆ Γ, so L ⊇ 4T₂L + 8M̃.
2. L̄ = (L + 2M̃)/2M̃ is a Γ̄-submodule of N̄² that lies in no line N̄⊗w̄ (otherwise Λ_out ⊆ ℤw + 2ℤ²).
3. N̄ has a 1-dim socle and 19 submodules. N̄² has 1009 submodules: 954 admissible, of which 25 are minimal admissible.
4. For each of the 25 minimal admissible V, T̄₂·V = N̄². Hence T₂L + 2M̃ = M̃ and 4M̃ ⊆ L. ∎

**Conclusion.** Theorem I gives min L·min L^# ≤ (4/3)·1·16 = 64/3 ≈ 21.3 < 64.8. **4612 is impossible.** This replaces the failed exponent-2 lemma: the right statement is about T₂ acting on the mod-2 reduction, for one well-chosen class.

**The 136 group is now 1 → 0. All 136 characters without 1-dimensional constituents are eliminated.**

## A7: characters with linear constituents (1 Jan 2027)

**Working set.** The A4 survivors, minus the Theorem-Q kills, that contain a linear constituent: **2542 characters** (`scripts/a7_make_list.py` → `routeA/a7_lin_list.g`). 133 survivors have no linear constituent; the 136 group was eliminated in A5–A6. This list replaces the "2590" quoted earlier.

**Glue-rank lemma (proved).**
- *Setup.* Let V_S be a G-invariant sum of constituents with complement V_rest and d = dim V_S. Put B = L ∩ V_S and P = π_S(L). Let K_S be the kernel of the action on V_S.
- *The basic bound.* Since L is integral, B ⊆ P ⊆ B^#. Hence min L·min L^# ≤ min B·min P^# ≤ γ_d²·|P/B|^{2/d}.
- *The glue.* H = P/B ≅ π_rest(L)/(L∩V_rest) is killed by the central glue exponent c_S.
- *K_S acts trivially on H:* (k−1)l ∈ L∩V_rest for k ∈ K_S.
- *Composition factors.* H_p ⊆ p^{−k}A/A with k = v_p(c_S), and this has k layers each ≅ A/pA. So the composition factors of H_p are K_S-trivial factors of A/pA, taken at most k times. Therefore |H_p| ≤ p^{k·min(t_p, d)}, where t_p is the total dimension of the K_S-trivial Brauer constituents of χ_rest mod p.
- *Bounding t_p without a Brauer table.* For any p′-subgroup Q ≤ K_S, taking Q-fixed points is exact, so t_p ≤ ⟨χ_rest|_Q, 1⟩. Cyclic Q can be read off the ordinary table.

**Result** (`gap/a7_glue_rank.g` → `results/a7_glue_rank.txt`; `scripts/a7_glue_rank_bound.py`): **1953 of 2542 killed.**

| group | characters | killed |
|---|---|---|
| 2.(A6×A6).2² | 1792 | all 1792 |
| (3×U4(2)):2 | 526 | 124 |
| 3^4:(M10×2) | 70 | 22 |
| 3^4.A6.D8 | 90 | 10 |
| 2.U4(2).2 | 14 | 5 |

For 2.(A6×A6).2² every character is 7 linear + 25 + 32, with t₂ = t₃ = 1. So |H| ≤ 48 and the bound is ≤ 9.9.

**589 left**, listed in `results/a7_glue_rank_survivors.json`. Next step: subgroup-sum exponents and p′-subgroup fixed dimensions, computed on concrete groups.

### A7, subgroup level (1 Jan 2027)

**Method** (`gap/a7_subgroup_bound.g`, with runs `gap/a7_run_*.g` on the concrete groups `routeA/a7_group_*.g` built by `gap/a7_build_*.g`). Both quantities are computed over all subgroup classes Q, from class distributions:
- **Exponent:** e_S = gcd(c_S, |Q|) over Q ≤ K_S without fixed vectors on V_rest.
- **t_p:** the minimum over p′-subgroups Q ≤ K_S of dim V_rest^Q.

**Totals** (`scripts/a7_combine.py` → `results/a7_status.json`): **2232 of 2542 killed.**

| group | characters | killed |
|---|---|---|
| 2.(A6×A6).2² | 1792 | 1792 |
| 3^4.A6.D8 | 90 | 90 |
| 2.U4(2).2 | 14 | 14 |
| (3×U4(2)):2 | 526 | 312 |
| 3^4:(M10×2) | 70 | 22 |
| (3×2.U4(2)):2 | 12 | 2 |

**310 left:**
- (3×U4(2)):2: 214
- 3^4:(M10×2): 48 (no concrete group yet; (3^4:M10)×2 and the index-2 subgroups of 3^4:CO4^-(3) don't match the library table)
- 2^(4+6):(A5×3):2: 12
- (3×2.U4(2)):2: 10
- 2^(1+6)_−.2^4.A5: 8 (subgroup run in progress; 12264 subgroup classes)
- the 2^6 groups and P50: 18

The survivors are limited by 1-dim pieces whose exponent is bounded only by c (e.g. 72). For d = 1 the bound is exact: min B·min P^# = h², with h the order of the cyclic glue. Killing these needs the true module-level exponent (h ≤ 8), as was done for 3^4.A6.D8 in A6i.

### A7: (3×U4(2)):2 fully eliminated (1 Jan 2027)

All 214 subgroup-level survivors of (3×U4(2)):2 are killed. Three new tools did it.

**(1) Annihilator glue lemma** (`scripts/a7_gamma_glue.py`).
- *Statement.* Let α ∈ ℤG kill V_rest. For l ∈ L, αl = α·π_S(l) lies in L ∩ V_S = B. So H = P/B is killed by J_S = Γ ∩ (End V_S ⊕ 0), where Γ is the image of ℤG in End V_S ⊕ End V_rest (one block per distinct constituent).
- *Bound.* With m_S the least scalar in J_S, |H_p| ≤ p^{v_p(m_S)·min(t_p, d)}.
- *Relation to earlier bounds.* m_S divides the central exponent c_S and the subgroup-sum exponent e_S. Checked on 1466 cases: no violations; strictly sharper in 1054.
- *Computation.*
  - Γ is computed p-adically by spinning, with HNF mod p^K. This is exact because |G|·(maximal order) ⊆ ℤG, with K = v_p(|G|) + 4.
  - v_p is subadditive over partitions of V_rest (products of annihilators). So constituents with zero pairwise exponent are dropped before the exact computation.
  - Integral forms of the 20 irreducibles come from `gap/a7_3u42_irrmats.g`.
- The 502 exact exponents are stored in `results/a7_3u42_mexp.json`.

**(2) 5-modular split criterion.**
- *Setup.* L_p is unimodular for p ≠ 5, so P_p = B_p^#. Also 5L^# ⊆ L, so B ⊆ P^# = L^# ∩ V_S ⊆ B/5 with [P^#:B] = 5^j, j ≤ d.
- *Consequence.* det B = 5^j·|H| and det P^# = 5^{−j}·|H|. Apply Hermite separately: min B ≥ 18 and min P^# ≥ 18/5 must both hold for one integer j.
- *Effect.* For d = 1 this forces h ≥ 18 instead of h ≥ 9.
- *Other groups.* On the existing data it also kills all 8 characters of 2^6:3.S6 and 2 more of (3×2.U4(2)):2.

**(3) Order bound and binary check** for λ-isotypic V_S.
- *Order bound.* (V_rest/A)^λ has a filtration whose pieces embed into (W/N)^λ. So |H_p| ≤ ∏_W max_N |(W/N)^λ|_p^{mult W}, computed over all p-local lattices N of each irreducible W (`gap/a7_3u42_modord.g` → `results/a7_3u42_modord.txt`).
- *Binary check.* For d = 2 there is an exhaustive search over integral binary B with min ≥ 18, discriminant exponent dividing m_S, p-parts within the caps, and P^# = B + (B^#)_5 with min ≥ 18/5 (`scripts/a7_binary.py`). For m_S = 12 the only solution is B = 12·[[2,1],[1,3]] with H ≅ (ℤ/12)². The order bound |H_2| ≤ 8 rules it out, which killed the last four (420, 550, 951, 1081).

**Reproduce:** `python3 scripts/a7_3u42_attack.py` → `results/a7_3u42_verdict.json`, 214/214, with no new exact computations needed from the stored exponents. How the kills split:
- split criterion, d = 1: 72
- split criterion, d = 2: 106
- split criterion, d = 3–20: 32
- binary check, d = 2: 4

**Totals** (`scripts/a7_combine.py`): **2456 of 2542 killed; 86 left.**
- 3^4:(M10×2): 48
- 2^(4+6):(A5×3):2: 12
- (3×2.U4(2)):2: 8
- 2^(1+6)_−.2^4.A5: 8
- 2^6.U4(2)(.2), 2^6:U4(2).2, P50: 10

### A7: the last 86 (2 Jan 2027): 82 killed, 4 open

**Concrete groups** (`gap/a7_build_86.g`, checked against the library tables; stored in `routeA/a7_group_*.g`):

| group | construction |
|---|---|
| 2^6:U4(2).2 | affine 2^6:GO^-(6,2) |
| 2^6.U4(2), P50 | PerfectGroup(1658880, 2) and PerfectGroup(1658880, 1) |
| 2^6.U4(2).2 | index-2 subgroup of N_{S54}(2^6.U4(2)) |
| 3^4:(M10×2) | 3^4:(M10 × ⟨−I⟩); the earlier failure was taking ×2 as a direct factor |
| 2^(4+6):(A5×3):2 | a maximal subgroup of PrimitiveGroup(416, 4) = G2(4).2 |

**Integral forms.**
- `gap/a7_prep_modules.g`: multiplicity-one coset actions, plus max order and exponent of (W/N)^λ over the p-local lattices N.
- `gap/a7_faithful_modules.g` and `gap/a7_e2_chi56.g`: faithful constituents, from subgroups that avoid the central involution.
- LGModule matrices form an *anti*-homomorphism (m_g m_h = m_{hg}). This does not affect annihilators or invariant lattices, but it matters when restricting to a subgroup.

**Killed:**

| group | killed | argument |
|---|---|---|
| 2^6 family (2^6:U4(2).2, 2^6.U4(2), 2^6.U4(2).2, P50) | 10/10 | λ + 27 + 36 with λ of multiplicity 1, so H is cyclic and h ≤ 2^{Σ exponents} ≤ 16 < 18 (split criterion) |
| 3^4:(M10×2) | 48/48 | the annihilator ignores multiplicities: 2-glue only between distinct linears (exact over G/G'); 3-glue only with the 60-dim, bounded by its lattice exponents and orders |
| (3×2.U4(2)):2 | 8/8 | exact annihilator including the faithful 8-dims (the (1+z) bound alone was one power of 2 short); order bound at 3, where the faithful constituents contribute 0; binary check |
| 2^(4+6):(A5×3):2 | 12/12 | see below |
| 2^(1+6)_−.2^4.A5 | 4/8 | central-involution bound on the faithful χ56 plus exact annihilator on the rest |

Details for 2^(4+6):(A5×3):2:
- Take S = the O_2-trivial part (both linears and χ3, d = 4).
- The sum over O_2 (which is 1024) kills the 60-dim, so there is no glue at 3 or 5.
- At 2, restrict to U ≤ K = ker χ3, with |U| = 10240. The 60-dim splits over U as 3 × 20, and the exact annihilator over ℤU gives exponent ≤ 4 for each of χ29–χ32 (`scripts/a7_a5x3_usub.py` → `results/a7_a5x3_usub.txt`).
- So |H| ≤ 4^4 and γ_4²·|H|^{1/2} = 32 < 64.8.

Verdicts: `results/a7_86_verdict.json`; evaluators: `scripts/a7_eval_lambda.py`, `scripts/a7_eval_central.py`.

**Open: 4600, 4603, 4606, 4609** (2^(1+6)_−.2^4.A5, character 32 + 16 + 10 + 5 + λ).
- The exact annihilator gives m_S = 24 including χ56, so the split criterion forces h = 24, B = ℤb with b·b ∈ {24, 120}, and H ≅ ℤ/24 with λ-action.
- The z-splitting argument (L_± = L ∩ V^{±z} are 2-elementary and D_+ ≅ D_−) would kill these if the trivial module were not a composition factor of χ56 mod 2. It is, with multiplicity 8, so the argument doesn't close.

**Status: 2538 of 2542 characters with linear constituents eliminated.** The 133 characters without linear constituents were eliminated in A5–A6. So Route A is down to these four characters.

### A7: the last four killed (2 Jan 2027). Route A screen exhausted.

These are 4600, 4603, 4606 and 4609 in 2^(1+6)_−.2^4.A5, with character 32 + 16 + 10 + 5′ + λ and 5′ = λ ⊗ χ5 (so χ17 = χ13 ⊗ χ5).
- **Setup.** Let Q = O_2 (order 2048). By Clifford, only λ and λ ⊗ χ5 contain λ|_Q on restriction to Q. So V_S = V_λ ⊕ V_5′ is the λ|_Q-isotypic part.
- **No odd glue.** (1/|Q|)·Σ_q λ(q)^{−1} q is p-integral for odd p, acts as 1 on V_S and as 0 on the rest. Hence H_S is a 2-group.
- **Bounding the 2-group.**
  - L ∩ V_S ⊇ (L∩V_λ) ⊕ (L∩V_5′) and π_S(L) ⊆ π_λ(L) ⊕ π_5′(L), so |H_S| ≤ h_λ·|H_5′|.
  - h_λ has 2-part ≤ 8, because m_λ = 24 exactly.
  - |H_5′| ≤ 2^{5·v}, where v = v_2(5′, rest) = 2 is the exact annihilator exponent (`scripts/a7_e2_last4.py` → `results/a7_e2_last4.txt`).
  - So |H_S| ≤ 2^13.
- **Kill.** The split criterion at d = 6 needs |H| ≥ 12755. (The exponent for V_S as a whole is 3, which alone would only give 2^18.)

**Result of the A4–A7 screen: all 2542 + 133 surviving characters are eliminated (status: `results/a7_status.json`).**

Scope of the statement. No extremal 5-modular lattice of rank 64 (det 5^32, min 18) admits a faithful action of any of the 837 ctbllib groups of order 10^5–10^13 screened in A3/A4, through any of its 10 575 admissible 64-dimensional characters. Two caveats:
- The 135 two- and three-local tables where the character enumeration was truncated are not covered.
- Groups outside the library, and orders below 10^5, are not covered.

By the plan's stop rule, the next step is C1.
