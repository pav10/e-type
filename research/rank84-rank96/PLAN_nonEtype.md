# PLAN_nonEtype — a certifiable non-E-type lattice of rank < 100 (30 Dec 2026)

Goal: a lattice X of rank n < 100 with min(X)·min(X*) > n, constructed so that the minima are **proved** by
algebra plus small computations — never "a Gram matrix whose minimum takes months to confirm". Planning round
by the planning model; verification notes added by the session.

## 0. Headline

1. **Theorem E2 (verified).** For characters with a = 0, the χ₆ part has 2-elementary 2-glue. With Hermite's
   bound this excludes all four k = 0 PSL₂(7) characters (t = 2, 3, 4, 6), with no datum list and no stage-3 list.
2. **Correction.** The earlier "t = 6 closed unconditionally" relied on the incomplete t = 6 datum list
   (ρ ≤ 3 only). E2 replaces that argument.
3. **PSL₂(7) should be finished as an exclusion theorem, not used to construct.** A rank-84 lattice with
   |S| = 168 cannot be certified on 4 cores / 15 GB (§3).
4. **Best target by certifiability: extremal 5-modular, n = 64, min 18.** Certificate design T (§2.1) needs
   rigorous enumeration only to norm 8–10, plus exhibited counts of short vectors.
5. **Honest prior.** Every witness below rank 100 is a packing-density record by 6–25 %. No route is above a few
   percent. The plan makes every failure a theorem and every success cheap to certify.

## 1. Theorem E2 and the k = 0 characters

**E2.** Let L be a ℤS-lattice, unimodular at 2, with character (t, 0, b, d, k), and L_Q = L ∩ V₆ᵇ. Then
2·L_Q^# ⊂ L_Q at 2. Hence D(L_Q)₂ ≅ Γ₂ ≅ D(L_P)₂ is 2-elementary, and |Γ₂| ≤ 2^{6b}.

*Proof.* There is z ∈ ℤ₍₂₎S with ρ₆(z) = 2, ρ₇(z) = 0 and ρ₁(z) = 0; χ₈ has 2-defect zero, so multiplying by
the principal-block idempotent also kills V₈. Then z·l = 2π_Q(l) ∈ L ∩ V_Q = L_Q, and π_Q(L) = L_Q^# at 2. ∎

*Verification (session).* `r84-nonisotypic/psl2-7-qside/glue_exponent.py`, exact, both S₄ classes:
(2·I₆, 0, 0) is in the ℤ₍₂₎-span of {(ρ₆(g), ρ₇(g), 1)} (coefficient denominator 7), and (I₆, 0, 0) is not
(denominator 14). Planner's control: permutation lattices give exponent 2 when a = 0, and ℤ/4 once χ₃ is present.

**Corollary.** For k = 0 the characters are (t, 0, t, 12 − t, 0) and r = t. Write L_Q = A₆⊗W + X′⊗M with
2M ⊂ W ⊂ M, [M:W] = 2^k, e = v₂(det W). Then:
- |D(L_Q)₂| = 2^{6e−6k}, so E2 gives **e − k ≤ r**;
- the odd part of det W is 3^{b₁}, with b₁ ≤ r/2 by the symmetry L ↦ √3L*, and 7 ∤ det W;
- Hermite applies with min W ≥ 8 and min_β M ≥ 4.

| t | constraints | verdict |
|---|---|---|
| 2 | e ≥ 4 and e ≥ 2k + 2, but e ≤ k + 2 | excluded |
| 3 | e ≥ 7, but e ≤ 6 | excluded |
| 4 | e ≥ 7 ⇒ k ≥ 3, but e ≥ 2k + 3 and e ≤ k + 4 ⇒ k ≤ 1 | excluded |
| 6 | only k = 3, e = 9 remains; no rank-6 W with min 8 and det 2⁹·27 exists (wenum, §5b of PLAN_stage3) | excluded |

The session rechecked the arithmetic by hand.

**Still to re-verify before writing up:**
- the normal form and the order formula (PLAN_stage3 §5a);
- the 7-adic argument for 7 ∤ det W;
- an independent rerun showing that e = 9 is empty.

## 2. Target choice by certifiability

**Design T ("theta plus counts").** Write θ_L = θ_ext + Σ aᵢfᵢ, with aᵢ = #{norm 2i} ≥ 0. Rigorous
enumeration fixes a₁ = … = a_j = 0. Exhibited counts N_j, obtained cheaply with group orbits, give one-sided
bounds that close the LP. The radius still needing rigorous enumeration is in the "Norm needed" column (float
LP; exact certificate is step A1).

| Target | Norm needed | Feasibility on 4 cores |
|---|---|---|
| n = 64, ℓ = 5, min 18 | 10 (with N₁₈), 8 (with N₁₈₋₂₂) | **feasible**: rank-64 enumeration near GH, hours to days |
| n = 72, ℓ = 5, min 20 | 10–12 | borderline, core-months |
| n = 84, ℓ = 3, min 16 | 8–10 | no: about 10¹⁵ nodes |
| n = 96, ℓ = 1, min 10 | 4–6 | no |
| n = 56 or 72, ℓ = 23 | — | no certificate: the theta test is vacuous |

Counts need |G| ≳ 10³ to hold the orbit representatives of 2.1·10¹⁰ minimal vectors.

**Other certificate types.**
- Ideal and Hermitian norm bounds are capped (dead ends 5, 8).
- Construction D loses determinant. For 7 copies of K₁₂ it gives det 2⁶⁰·3⁴²; route C is a one-day kill test.
- Mordell–Weil lattices: no certificate for min(L*).
- Glue cosets: rank-72 closest-vector problems, so not a certificate.

## 3. The PSL₂(7) programme

- **Certification is infeasible.** Direct enumeration to norm 14 in rank 84 is out of reach by more than 2³⁰.
  Design T would need core-years plus about 7·10⁸ orbits.
- **Value as exclusion: high and cheap.** E2 and the glue-exponent table turn each character into a Hermite or
  small-enumeration problem on multiplicity lattices.
- **Steps.**
  - P1: write up the k = 0 exclusion.
  - P2: k > 0 characters. For a = 0, E2 holds with b = t + k and 7ᵏ | det W, which gives finite W lists
    (wenum2). For a > 0, the χ₃ part has glue exponent 4, and 8 jointly with χ₆.
  - P3: the same for U₃(3) and PGL₂(7).
  - Then stop.

## 4. Routes, ranked by (chance) × (certifiability)

| Route | What it is | Certificate | Chance | If it fails |
|---|---|---|---|---|
| **A** | n = 64, ℓ = 5: classification of G-lattices by multiplicity lattices, for non-isotypic characters of groups with \|G\| ≥ 10³ | design T | ≤ 2 % | theorem: no extremal lattice with these symmetries |
| B | n = 64, order 17: Hermitian neighbour hill-climb (mass 10⁴⁰) | design T, marginal (\|G\| = 34) | < 1 % | — |
| C | provable-distance constructions (Construction D, Turyn-type) | free | < 1 % | one-day theorem that the family is capped |
| D | n = 72, ℓ = 5, by A's method | design T, borderline | < 1 % | exclusions |

**Start with A.**

## 5. Route A: what to prove before searching

- **A-T1.** Exact certificate lemma: a₁ = … = a₅ = 0 together with N₁₈ ≥ 21 281 280 000 ⇒ min 18.
- **A-T2.** Glue-exponent theorem for any (G, p), giving |Γ_p| ≤ p^{c·rank}.
- **A-T3.** Normal form Σ X_h ⊗ N_h. Multiplicity lattices have small rank, so Kitaoka gives
  min(X ⊗ N) = min X · min N.
- **A-T4.** Kills by Hermite, the split-vector bound, and design restrictions.
- **A-T5.** Dual symmetry L ↦ √5L*.

## 6. Steps (all checkpointed per item)

| Step | Script | What it does | Cost |
|---|---|---|---|
| P1 | `glue_exponent.py` (done: the E2 check) | E2 | done |
| P1b | `k0_exclusion.py` | Hermite table + wenum rerun | 1 min |
| P1c | `check_95.py` | the old L_P list against E2 | 10 min |
| P2 | `kpos_qside.py` | k > 0 characters | hours |
| A1 | `theta_certificate.py` | exact Farkas certificates; validate on K₁₂, Leech, P₄₈, Γ₇₂ | minutes |
| A2 | `enum_calibrate.py` | node counts at norms 8 and 10 in rank 64 | 1 day |
| A3 | `glue_exp_generic` | exponent tables for groups with \|G\| ≥ 10³ from `results/r64g_*` | minutes |
| A4 | `mult_lattice_screen.py` | dead / finite list per character | hours |
| A5 | `mult_lattice_build.py` | candidates + LLL/BKZ kill | hours to days |
| A6 | `certify64.py` | enumeration to norm 8–10, orbit counts, certificate, dual | days |
| C1 | `constrD_bound.py` | route C cap | 1 day |

**Stop rule.** If A4 kills every character with |G| ≥ 10³, record the theorem and run C1. Route B only if A2
shows the norm-10 enumeration takes under a week.

## 7. Flags

- The design-T radii come from a float LP; exact certificates are step A1.
- Enumeration costs are estimates until A2 measures them.
- Exhibiting all 2.1·10¹⁰ minimal vectors by orbit closure is untested.


## A1/A2 results (31 Dec 2026)

**A1 (scripts/theta_certificate.py, results/theta_certificate.json), exact, Farkas-verified.**
- Validation: the extremal theta series is unique and reproduces the kissing numbers 21 281 280 000 (64/5), 119 421 161 244 (84/3), 756 (K12).
- Certificate C(J; counts): if L and L' have no vectors of norm <= 2J (rigorous enumeration) and the exhibited counts hold, then min L = min L' = 18.

| target | enumerate to norm | counts to exhibit at norm |
|---|---|---|
| 64/5 min 18 | 16 | none |
| | 10-14 | 18 |
| | 8 | 18, 20, 22 |
| | <= 6 | not enough |
| 72/5 min 20 | 12 | 20 |
| | 10 | 20, 22 |
| 84/3 min 16 | 14 | none |
| | 10 | 16 |
| | 8 | 16, 18, 20 |

- Modularity (L ≅ L', so a_j = b_j) does not lower any radius, but it halves the work: only L needs enumerating.

**A2 (scripts/enum_calibrate.py, scripts/enum_rate.py, results/enum_calibrate.json).**
- Rigorous fplll enumeration on a random genus member (BKZ-30) took 17 s to norm 6 and 689 s to norm 8.
- These agree with the Gaussian-heuristic node estimate (about 1e8 nodes/s on one core).
- Extrapolated single-core times: norm 10 about 4.7 h (about 1.2 h on 4 cores), norm 12 about 3.4 days.

**Consequence for route A.** A candidate is certifiable in a few hours if we either
- enumerate to norm 10 and exhibit the 21 281 280 000 minimal vectors as orbits, which needs |Aut| >= 10^5 or so, so that the orbit-stabiliser count is a short list; or
- enumerate to norm 8 and exhibit the counts at norms 18, 20 and 22 (6.7e12 at norm 22), which needs a large group.

So the group requirement in A4 is not only heuristic: it is what makes the certificate cheap.


## A3/A4 results (31 Dec 2026): component screen

Full table: results/a4_screen.md. Code: gap/a3_chars64.g, gap/a3_cexp.g, gap/a3_maxes.g, scripts/a4_screen.py. Data: research/rank84-rank96/routeA/.

- **Lemma.** Split V by a G-stable set S of constituents, rank r. If an element of ℤG acts as c on V_S and as 0 on the rest, then c·(L∩V_S)^# ⊂ L*. Hence min·min# of L∩V_S is at least 64.8/c², and the case dies if γ_r² < 64.8/c².
- **How c is bounded.**
  - Exact at p when the mod-p reductions share no Brauer constituent: no glue, c_p = 1.
  - Otherwise the p-part of the least c reachable by class sums of G, or by class sums of G times class sums of a subgroup H.
  - The bound is weaker than the full group algebra. On PSL₂(7) it gives 14, where E2 gives 2.
- **Run.** 837 library groups of order 10^5–10^13 and 10 575 faithful 64-dimensional characters with allowed element types.
  - 5 739 are killed directly.
  - 2 138 more are killed via subgroups: stored subgroup tables, and every cyclic subgroup through power maps.
  - **2 698 survive**, in 25 groups: 2.(A6×A6).2² has 1797, (3×U4(2)):2 has 586, and the rest are 2- and 3-locals, 2.M12 and the 2^{1+6}_-.U4(2) family.
  - 135 two- and three-local tables are not covered, because the character enumeration was truncated.
  - Example of a full kill: U5(2), whose 44 + 20 are Brauer-disjoint at every prime, so L would split orthogonally with a rank-20 summand.
- **What is left is structural.** 2 590 of the survivors contain 1-dimensional constituents, i.e. a part on which a large perfect normal subgroup acts trivially.
  - Their glue exponents need module-level bounds, such as coinvariants H_0(N, ·), or explicit groups with abelian subgroups (a Klein four-group would give c = 4).
  - About 108 survivors (15 isotypic) need multiplicity-lattice classification or explicit construction (A5).


## A5a (31 Dec 2026): the 136 survivors without 1-dimensional constituents

Code: gap/a5_iso.g, gap/a5_fusrun.g, gap/a5_e8span.g, scripts/a5_iso_screen.py. Data: routeA/a5_{iso,fus}.txt.gz, routeA/a5_left136.json.

- **Theorem M (multiplicity lattices).**
  - Setting: H ≤ Aut(L), and W is a rational constituent of V|_H with Schur index 1 and End field K.
  - Hypothesis: the image of ℤ_pH on W is End_{O_p}(X_p) for every p ("W globally irreducible").
  - Conclusion: by Morita, L ∩ V_S = X ⊗_O N on the W-isotypic component, where N has O-rank m.
  - Split vectors then give min(L_S)·min(L_S^#) ≤ (R/[K:K₀]²)·γ'(X)²·γ'(N)², with R = |d_K| for K imaginary quadratic.
  - The component lemma supplies the lower bound 64.8/c_S².
- **Sufficient condition from characters** (fails at ramified primes):
  - at unramified p: the Galois conjugates of ψ stay irreducible mod p and pairwise distinct;
  - at ramified p: O_p must lie in the image, which the central characters can certify.
  - For 2.U4(2) the central characters only reach ℤ + 30·O. So the condition is instead proved exactly by gap/a5_e8span.g:
    - 2.U4(2) is the derived group of C_{W(E8)}(ω);
    - the ℤ-span of its 51 840 matrices on E8 equals End_{ℤ[ω]}(E8), with index 1.
- **Corollary (E8 family).** Suppose some 2.U4(2) ≤ Aut(L) acts on a component through m copies of its faithful rational 8, and the component has glue exponent c. Then γ_{2m}²·c² ≥ 21.6.
  - This kills all 32 survivors of (3×2.U4(2)):2, 2×2.U4(2).2, 2.U4(2).2 and 2.(A4×U4(2)). Either m = 8 with c = 1, or m = 4 with c = 2 from the central involution.
- **Left: 104 characters.**
  - **Quaternionic or absolutely irreducible single modules:**
    - the 64 of 2^{1+6}_-.U4(2)(.2) and 3×…;
    - the 2×32 of 2.M12 and of 2.(A6×A6).2²;
    - the 2.M12.2 variants.
    - Under global irreducibility each is one lattice up to similarity, so one explicit γ' computation each (an upper bound by BKZ suffices).
  - **Small "almost trivial" parts:** (3×U4(2)):2 (48), (D10×2.(A5×A5).2).2 (30), 2^{4+6}:(A5×3):2 and 3^4.A6.D8 (60 + 2×2), 2^{1+6}_-.2^4.A5.
    - These are rank-2 or rank-4 pieces on which a large perfect subgroup acts trivially. The obstruction is the same as for the 2 590 survivors with 1-dimensional constituents: the glue exponent of the fixed part.

## A5b (31 Dec 2026): mod-5 form obstructions

See results/a5_mod5.md.
- **Theorem Q (orthogonal submodule).** The quotients L/5L^# and L^#/L are 32-dimensional orthogonal F_5 G-modules. So symplectic simples occur with even multiplicity, non-self-dual simples pair with their duals, and the Brauer characters are Frobenius-stable.
- **Q+ (plus type, forced by the genus).**
- **Clifford–Frobenius.** Kills the 2^{1+6}_-.U4(2) family.
- **Symplectic single modules.** Kills the 2.(A6×A6).2² indicator −1 cases.
- **Result:** 104 → 89.
- **Next tool:** a lattice-graph bound for multi-component cases. It depends only on c_5 = 1, using L^# ∩ V_S = (L_S at p ≠ 5, L_S^# at 5).

## A6 (31 Dec 2026): lattice-graph bound

See results/a6_lattice_graph.md.
- **Theorem G.** For a multiplicity-one, absolutely irreducible component V_S with c_5 = 1:
  - L_S = (N, λF), with N from the finite H-lattice graph and λ restricted by v_p(c) and by integrality and evenness;
  - min L_S ≥ 18 and min(L_S + 5-part of L_S^#) ≥ 18/5;
  - in particular, if c_p = 1 for some p ≠ 5, a p-modular invariant lattice must exist.
- **Result.** (3×U4(2)):2 goes from 48 to 8, so the 136 group goes from 89 to 49.
- **Next.**
  - Extend to c_5 > 1, where M'_5 runs over the intermediate 5-adic lattices; this is needed for the D10 family.
  - Build explicit groups for 2^{1+6}_-.2^4.A5 and 2.(A6×A6).2².
  - Apply the 2- and 3-modular existence test to the 2 590 survivors with 1-dimensional constituents.

## A6b (31 Dec 2026): D10 coupled gluing

- (D10×2.(A5×A5).2).2 is realised explicitly (icosians × ℚ(ζ5)), with all constituent lattices built.
- Local glue analysis: 2-adic composition-factor argument (16 kills) plus 5-adic factor-level conditions (4 kills). 30 → 10.
- 136 group: 49 → 29. See results/a6_lattice_graph.md.

## A6c (31 Dec 2026): D10 module-level 5-glue

- Exhaustive module-level 5-adic gluing test, with a positive control (N⊗ℤ²).
- None of the remaining 10 D10 characters admits a glue; the obstruction is isotropy, a square-class condition over F_5.
- The D10 family is eliminated. 136 group: 29 → 19.
- Same method next for (3×U4(2)):2 (8 left) and the remaining small families.

## A6d (31 Dec 2026): (3×U4(2)):2 coupled gluing

- Exact Brauer layers of the discriminant modules at 2 and 3.
- Every admissible component lattice carries a mod-p factor that occurs in no other constituent, so no Lagrangian glue exists.
- The family is eliminated. 136 group: 19 → 11.
- Remaining: 2^{1+6}_-.2^4.A5 (5), 2.(A6×A6).2² (3), 3^4.A6.D8 (2), 2×2.M12 (1).

## A6e (31 Dec 2026): 2^{1+6}_-.2^4.A5

- Built explicitly. Suz's extension is the Sp4(3)-twisted one.
- Theorem G on the 32 (c = 2) kills 4 of 5, with no admissible lattice. 4612 (2·32, isotypic) remains.
- 136 group: 11 → 7.

## A6f (31 Dec 2026): 2.(A6xA6).2^2

- G is built in Spin(12).
- 4521 = 24 + 25 survives Theorem G but dies by local glue: no 5-glue (distinct irreducible reductions); 2-depth ≤ 1 (no isomorphism mod 4 with the ε-twist); no 3-glue (no class reduces mod 3 to an ε-twisted class).
- 3080 ~ 4522 (isotypic) remain.
- 136 group: 7 → 6.
- Next: an isotypic (M_2(Q)) method for 3080/4522 and 4612, or the 3^4.A6.D8 / 2x2.M12 families.

## A6g (1 Jan 2027): isotypic method

- Theorem I: min L·min L^# ≤ (4/3)·γ'(N)²·[Λ_out:Λ_in]. The index is q-local, so it reduces to a finite BFS at the one prime with several lattice classes.
- 3080 and 4522 are dead (worst bound 64 < 64.8).
- 4612: bound ≤ 21.3 on ~12k lattices. Closing it needs an exponent-≤2 lemma or a GL2(Z_2)-orbit enumeration.
- 136 group: 6 → 4.

## A6h (1 Jan 2027): 4612, the exponent-2 lemma

- The lemma is false (62 classes give exponent-4 normalised lattices).
- Split lattices: bound ≤ 42.7. Non-scalar glue normal form proved, but 54 975 length-1 glues make it infeasible.
- Unimodular-slice sandwich: ≤ 85.3, not enough.
- 4612 open. Needs S-dependent input.

## A6i (1 Jan 2027): 3^4.A6.D8 (4707, 4753) killed

- Pair form of Theorem I on B = L∩W ⊆ P = π_W(L), W = 2·χ5 (D8).
- 3-adic glue exponent 3 on all 144 classes of each 60, so index ≤ 9. 2-adic spread ≤ 4.
- Bound 48 < 64.8.
- 136 group: 4 → 2 (4612, 2x2.M12).

## A6j (1 Jan 2027): 2x2.M12 (4660) killed

- The z2 eigenspaces X, Y (glue exponent 2) plus 5-adic homogeneity place one 12 and one 20 as the 5-modular pieces.
- Hermite kills the case where both sit on one side.
- Otherwise k = 32 forces L_X/√2 to be 2-unimodular. The 10-dim mod-2 factors force D = (Z/8)^10, a 2-adic shape no 12-class has.
- 136 group: 2 → 1 (only 4612).

## A6k (1 Jan 2027): 4612 killed; the 136 group is done

- Class 50 (γ'^2 = 1): T_2 = {y : 4y in Γ}, with T̄_2 of dimension 984.
- T̄_2 V = N̄^2 for all 25 minimal admissible submodules V of N̄^2, so Λ_in ⊇ 4Λ_out for every lattice.
- Bound 64/3 < 64.8.
- All 136 characters without 1-dim constituents are eliminated. Next: the 2590 survivors with 1-dim constituents.

## A7 outcome (2 Jan 2027)

The A4 stop rule is met: every surviving character of the 837 screened groups (order 10^5–10^13) is eliminated. Caveat: the 135 two- and three-local tables with truncated character enumeration are not covered. Details are in results/a6_lattice_graph.md, sections A5–A7.

New theoretical tools from A7:
- annihilator glue lemma
- 5-modular split criterion
- order bound
- binary check
- central-involution and O_p-twisted projections
- subgroup restriction of the annihilator

Next: C1 (route C cap), and the 135 truncated local tables.

## A8 (2 Jan 2027): the 135 truncated tables

A new enumerator makes the character enumeration complete on all 135 tables. With the new 5-adic lemma, 122 are eliminated and 13 remain open. Details: results/a8_truncated135.md.
