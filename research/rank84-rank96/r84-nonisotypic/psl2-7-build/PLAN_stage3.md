# Stage 3–5 design (28 Dec 2026)

Character convention (checked by rank): (t, a, b, d, k) are the multiplicities of 1, 3+3̄ (the rational 6-dim
module), 6, 7 and 8, so t + 6a + 6b + 7d + 8k = 84 and t + d + 2k = 12. Example: (6,0,6,6,0) has V_P = V₁⁶ ⊕ V₇⁶
(rank 48) and V_Q = V₆⁶ (rank 36).

## 1. What stage 3 must produce

L_P = L ∩ V_P is an S-stable even overlattice of Λ_P of 2-power index with εL_P = F, minimum ≥ 16 and
log₂|D(L_P)₂| ≤ 18a + 12b (PLAN_stage34 A3, A8). The 2-discriminant D(L_P)₂, with its S-action and form, has to be
matched by the Q side (Γ₂).

## 2. Two exact reductions (proved)

**R1 (only 3 and 3̄).** 7 is a unit at 2, so ε = N_P/7 is an idempotent of ℤ₂S and εL_P = F. Hence ε kills
D = (Λ_P*/Λ_P)₂ and every glue module, so their composition factors are only 3 and 3̄ (1 and 8 have P-fixed vectors).

**R2 (Morita).**
* h = u(1−ε) with u = (1+y+y²)/3 is an idempotent orthogonal to ε, and ε + h generates the principal 2-block
  (P(1), P(3), P(3̄)).
* Hence L_P ↔ H′ = L_P ∩ hV: a rank-2d lattice, 2-adically a module over the Hecke field ℚ(√−7) (2 = p·p̄), with
  L_P = Λ_P + ℤS·H′.
* A minimal step is H′ → H′ + ℤw with w ∈ H′/2 a joint Hecke eigenvector, isotropic in the S-sense, with εS·w ⊂ F.
  Each step multiplies [L_P : Λ_P] by 2³.
* Implementations:
  - `stage3.py`: steps on (D^y)[2] in the full rank, centraliser orbit reduction;
  - `stage3b.py`: the Morita form.

  Both give the same list on datum 5 (5 candidates). Datum 4 (90) is being rechecked.

## 3. Feasibility (measured, plus a counting argument)

* **Measured.**
  - At the root nearly every Hecke eigenline is admissible: 126 at t = 4 and 6, and 254 at t = 3.
  - About 10–25 % of the children get a vector of norm ≤ 14.
  - In rank 2d the slice H′ never violates minimum 16; all pruning comes from the full L_P.
  - Depth needed: (log₂|D(Λ_P)| − bound)/6 steps, which is 2 for t = 6, 6–12 for t = 4, 14 for t = 3 and 20 for t = 2.
* **Count.** A final L_P for t = 3 has rank 66 and det ≤ 2³⁶·3⁴²·7³. Minimum 16 only means a Hermite invariant of
  about 5, far below the extremal range in dimension 66. So L_P is not rigid, and the number of admissible L_P (all
  orders of glue, divided by C(T)) is expected to be astronomically large for t ≤ 4.
* **Decision.**
  - Complete stage-3 lists are made for t = 6 only: **done, 90 + 5 L_P up to C(T)**.
  - For t ≤ 4, stage 3 is not used for exclusion. If t = 6 fails, it is used later as a guided (beam) search with
    the Q-side invariants fixed first.

## 4. Stage 4 for (6,0,6,6,0): the Q side is a rank-6 classification

* **V_Q = V₆ ⊗ W.** Here W = ℚ⁶ and End_S(V₆) = ℚ. V₆ is realised on A₆ = {x ∈ ℤ⁷ : Σx = 0}, with PSL₂(7) acting
  2-transitively on the 7 points; the permutation character is 1 + 6.
* **S-lattice types of V₆ at 2, 3 and 7.** These are finitely many up to scaling, because the reductions are
  multiplicity-free (mod 2: 3 + 3̄; mod 7: 1 + 5). Hence (A9, to be verified as C10–C13):

      L_Q = A₆ ⊗ W + X′ ⊗ W⁽²⁾ + A₆* ⊗ (W ∩ 7W^∨),

  where W is a rank-6 ℤ-lattice and W⁽²⁾, W ∩ 7W^∨ are its 2- and 7-adic modifications.
* **Conditions.**
  - min(A₆) = 2, so min(W) ≥ 8 (and ≥ 4 on W⁽²⁾, ≥ 19 on W ∩ 7W^∨, per A9).
  - det: L has no 3-glue between P and Q, so L_Q ⊗ ℤ₃ is 3-modular with det 3¹⁸.
  - D(L_Q)₇ ≅ −D(L_P)₇, with Γ₇ = 1⁶, the 7-glue between L₁ and the 6-part. D(L_Q)₂ ≅ −D(L_P)₂ as S-modules with
    forms.
* **So W lives in a few genera of rank 6, minimum ≥ 8, bounded det** (computed from the L_P candidates). Those genera
  are enumerated by Kneser neighbours, `qfisom` and a mass check. This is small.

## 5. Stage 5: assembly

For each pair (L_P, L_Q) and each S-equivariant anti-isometry Γ₂: D(L_P)₂ → D(L_Q)₂ and Γ₇ (up to the centralisers):

1. Form L = L_P + L_Q + graph(Γ).
2. Check that L is even with det 3⁴².
3. Check min L ≥ 16 and min √3L* ≥ 16 (LLL, then qfminim; BKZ if needed).

The number of glue maps is |Aut| of the discriminant data modulo C(T) × Aut(W). It is expected to be small, because
the glue modules are sums of the simples 3, 3̄ (2) and 1 (7).

## 5a. Results of steps 1–2 (`psl2-7-qside/`)

* **S-lattice types of V₆ are chains** (`v6_types.py`).
  - p = 3: A₆/3A₆ is irreducible.
  - p = 7: one proper submodule, of dimension 1.
  - p = 2: A₆/2A₆ is uniserial 3 → 3̄. The only proper submodule is X′/2A₆ (the simplex code), where X′ is the
    index-8 sublattice: min X′ = 4, and 2-adically X′ is √2·unimodular.
* **No 3-glue and no 7-twist.** 6 has 3-defect zero and 7 has 7-defect zero.
  - So L_Q⊗ℤ₃ = A₆⊗W₃, and W is 3-modular of determinant 3³ at 3.
  - 7: D(L_Q)₇ = (A₆*/A₆)⊗W/7W is the trivial module of order 7⁶, and it matches D(L_P)₇ = 7⁶ (in the L₁ part).
    So 7 ∤ det W.
* **Normal form.** L_Q = A₆⊗W + X′⊗M, where (W, M) are rank-6 lattices in (ℚ⁶, β) with 2M ⊂ W ⊂ M and
  [M:W] = 2^k. Conditions:
  - β is integral on W, and β(M,M) ⊂ ½ℤ;
  - min W ≥ 8 and min M ≥ 4 (Kitaoka, rank 6 < 44, so min A₆⊗W = 2·min W);
  - log₂|D(L_Q)₂| = 6·v₂(det W) − 6k must equal log₂|D(L_P)₂|.
* **Hermite bounds.** v₂(det W) ≥ 9 and v₂(det W) − 2k ≥ 3.
* **Coarse 2-adic shape test** (`qside_ords.py`, diagonal 2-adic W, all twists J). The exponent pattern of D(L_Q)₂
  matches the pattern of D(L_P)₂ for **all 95 t = 6 candidates**. So nothing is excluded at this level; the real
  test is the genus of W with min ≥ 8.

## 5b. W enumeration (`psl2-7-qside/wenum.py`, `wfilter.py`, `data_wenum/`)

* **Method.** All integral rank-n lattices with min ≥ m and det = D, by a dual-shortest flag.
  - L_{k−1} = L_k ∩ u^⊥, with u shortest in L_k^#. So d_{k−1} ≤ γ_k·d_k^{(k−1)/k}, and d_{k−1} ≥ m^{k−1}/γ_{k−1}^{k−1}.
  - L_k = L_{k−1} + ℤ(x + y), with x ∈ L_{k−1}^#/L_{k−1} and |y|² = d_k/d_{k−1}.
  - Deduplication by invariants and `qfisom`.
* **Validation.**
  - Reproduces E₆ (6, 2, 3), D₄, E₈ and D₆ as the unique classes.
  - Agrees with brute-force Minkowski enumeration on rank 3 for D ∈ {30, 54, 100, 108, 128} and m ∈ {3, 4}.
* **Determinant windows are tight.** Minimum 8 forces each rank-k sublattice of the flag into a narrow range of
  determinants:

  | rank k | 1 | 2 | 3 | 4 | 5 |
  |---|---|---|---|---|---|
  | det window, e = 9 | [8, 8.8] | [48, 57.5] | [256, 308] | [1024, 1313] | [4096, 4699] |

* **e = 9 (det 13824): no lattice at all.** There is no rank-6 lattice with min 8 and det 2⁹·27. This kills:
  - v₂(det W) = 9;
  - the k = 0 and k = 6 options for log₂|D(L_P)| = 54;
  - k = 1 and k = 5 for log₂|D(L_P)| = 48.
* **e = 10 (det 27648): 82 classes, of which 3 survive the 3-adic conditions.** The conditions are D(W)₃ = (ℤ/3)³ and
  min √3·W^(3) ≥ 8, the latter from min √3L* ≥ 16. The three survivors have D(W)₂ = (2)²(16)², (32)² and (2)⁴(8)², all
  even.
  - For both k = 0 (A₆⊗W) and k = 6 (X′⊗M, √2M = W) the discriminant patterns of L_Q are {1:12, 4:12}, {5:12} and
    {1:24, 3:12}.
  - Only {1:24, 3:12} occurs among the L_P: one candidate of datum 4 and one of datum 5.
  - **So for log₂|D(L_P)| = 60 with k ∈ {0, 6}, exactly 2 L_P × 1 W × 2 shapes remain for assembly.**
* **Still open.** Every case with 1 ≤ k ≤ 5 needs W or √2M with e ≥ 11 (in pairs such as (10,12), (11,11),
  (12,12), …), and so do log₂|D(L_P)| ∈ {66, 72} with k = 0 (e = 11, 12).
  - e = 11 runs: 24270 rank-4 classes, rank 5 in progress.
  - e ≥ 12 needs a numpy or C version of `extend` (the class loop over L^#/L).
* **Assembly needs a 7-glue.** Besides the 2-glue, the assembly includes an anti-isometry
  D(L_P)₇ = 7⁶ → (A₆*/A₆)⊗W/7W between two trivial S-modules. This is not a small group, so it should be treated as
  a rank-12 genus problem: an overlattice of L₁ ⊕ √(6/7)·W.

## 5c. Fast enumerator and Q-side pairing (`wenum2.py`, `qpairs.py`)

* **`wenum2.py`.** Same flag, with these changes:
  - numpy class loop;
  - an exact canonicity filter: the parent must come from a shortest dual vector;
  - a streaming mode for the last two ranks;
  - multiprocessing and checkpoints;
  - `--qside` filters applied inside the workers.
* **Exact divisibility pruning.** If exp D(W) | N, then a primitive corank-r sublattice has det ∈ (D/N^r)ℤ, because
  det L = det W · det(L^⊥ ∩ W^#). With N = 96 = 2⁵·3 (below) and e = 12, d₅ ≡ 0 mod 1152 and d₄ ≡ 0 mod 12.
* **Validation.** Same counts as `wenum.py` on (2000, 6, 4), (27648, 8, 6) and the rank-3 tests. (7000, 6, 5) gives
  4139 with every new-version setting; the old version timed out on it, so it is only a self-consistency check.
* **Exponent bound (proved).** exp D(L_P)₂ ≤ 8 for every candidate, so 8L_Q^# ⊂ L_Q. With A₆⊗2M ⊂ A₆⊗W ⊂ L_Q ⊂ A₆⊗M,
  this gives:
  - exp D(W)₂ ≤ 2⁵ (and ≤ 2³ when k = 0);
  - exp D(√2M)₂ ≤ 2⁴.

| e (det 2^e·27) | all classes, min ≥ 8 | after 3-adic, dual and exponent filters | time |
|---|---|---|---|
| 9 | 0 | 0 | — |
| 10 | 82 | 3 | 6 s |
| 11 | 51,759 | 12 | 14 min unfiltered; 14 s filtered |
| 12 | — | 254 | 5 min |
| 13 | — | 1740 | 36 min (streaming, resumable) |

* **Pairing (`qpairs.py`).** For each shape (ℓ, k), with ℓ = log₂|D(L_P)|/6, it starts from whichever of W
  (e = ℓ + k) or √2M (e = ℓ − k + 6) is enumerated.
  - It builds the partner (M = W + ½S with S ⊂ rad(W/2W), or W ⊂ M of codimension k with β(W, M) ⊂ ℤ).
  - It filters both lattices, checks that L_Q is even, and compares the discriminant pattern of L_Q with every L_P.
* **Result with e ≤ 13: 44,740 matches (not reduced up to Aut), still covering 87 of the 95 L_P.** (With e ≤ 12 it
  was 22,402 matches on the same 87.)
  - Only (11,3), (12,2), (12,3) and (12,4) remain uncovered; they need e = 14 (and e = 15 for (12,3)).
  - 8 L_P have no Q partner in any covered shape.
  - So the discriminant pattern does not select much; the real filter is assembly (full discriminant forms,
    2- and 7-glue, minimum).

## 5d. Assembly design: the 7-glue lives in the rank-12 lattice T = L^H (H ≅ S₄, a point stabiliser)

* **Characters.** H has index 7, with permutation character 1 + 6. So dim V₆^H = 1 and dim V₇^H = ⟨χ₇, 1 + χ₆⟩ = 0,
  and T := L^H = L ∩ (V₁⁶ ⊕ e⊗ℚ⁶) has rank 12, where e = 7e_p − Σe_i ∈ A₆ with |e|² = 42.
* **T is unimodular at 7.** |H| = 24 is prime to 7, so the projector (1/24)Σ_h h is 7-integral and L⊗ℤ₇ splits
  orthogonally as T⊗ℤ₇ ⊕ complement.
* **Its pieces.**
  - T_P = L_P^S, of rank 6.
  - e mod 2 has weight 6 and is not in the simplex code, so X′^H = ℤ·2e. Hence
    T_Q = L_Q^H = e⊗W + 2e⊗M = e⊗W ≅ √42·W.
* **The 7-glue is exactly the 7-glue of T.** D(L_Q)₇ = (A₆*/A₆)⊗W/7W, and A₆*/A₆ is generated by the H-fixed class
  e/7, so every 7-glue vector can be taken H-fixed: p + (e/7)⊗w. So T is a 7-unimodular overlattice of
  T_P ⊕ √42·W, and choosing the 7-glue means choosing T.
* **Necessary conditions on T.** min T ≥ 16, and the dual condition on T^# ∩ (…). Glue vectors have norm
  |p|² + (6/7)|w|².
* **Plan.**
  1. For each matched (L_P, W), search over the 7-glue (anti-isometries between 6-dimensional ℱ₇-quadratic spaces)
     by backtracking with min T ≥ 16 pruning, and measure the branching.
  2. Then for each surviving T, choose the S-equivariant 2-glue (Aut_S D(L_Q)₂ ≅ O of the multiplicity form, which
     is small) and test min L ≥ 16 and min √3L* ≥ 16.

## 5e. 7-glue: exact coset test (`psl2-7-qside/assemble7.py`)

* **Exact condition.** L contains the whole coset (c + L_P) + (φc + L_Q) for each 7-glue class with trivial 2-part. So
  for all c ≠ 0, with N_X the coset minimum in L_X + (L_X^#)₇:
  - N_P(c) + N_Q(φc) ≥ 16, and
  - q_P(c) + q_Q(φc) ≡ 0 (mod 2).

  This is stronger than the T = L^H version (§5d), which only sees H-fixed vectors.
* **Q side.** Every nonzero class has N_Q ≥ 48/7, attained by (e/7)⊗w with |w|² = 8. So only P-cosets with
  N_P < 64/7 constrain: 2–6·10⁴ of the 117,648 cosets. The Q side has about 500–760 cosets below 16.
* **Hall test** (threshold bipartite graph per q-class; linearity of φ ignored). It always holds, with slack about 10⁴.
* **Expected number of violated pairs for a uniformly random anti-isometry**, sampled on 6 candidates (match 0 each):

  | candidate | (5,0) | (5,1) | (5,2) | (5,4) | (4,2) | (4,43) | (4,80) |
  |---|---|---|---|---|---|---|---|
  | E | 4.5 | 7.3 | 13.0 | 13.0 | 12.3 | 12.3 | 12.3 |

  So between e^−13 ≈ 2·10⁻⁶ and e^−4.5 ≈ 1 % of φ pass. Since |O₆(7)| ≈ 10¹³, the 7-glue leaves roughly 10⁷–10¹¹
  choices per pair, even modulo C(T)×Aut(W) of order ≤ 10⁴.
* **Conclusion.** The 7-glue cannot rule out a pair, and cannot be searched exhaustively. The decisive filter has to
  come from the 2-glue first:
  - The 2-glue is S-equivariant (Aut_S of the multiplicity form, small), so it has few choices.
  - The 2-only classes then give the same exact coset test with almost no freedom.
  - Mixed (2,7) classes give |D₂|·|D₇| further conditions on φ.
  Next: identify S on both sides (PSL₂(7) from `lambda_p` with GL₃(2) on the Fano points, up to the outer
  automorphism), compute Hom_S(D(L_P)₂, D(L_Q)₂), and run the 2-only coset test.

## 5f. 2-glue (`psl2-7-qside/glue2.py`, `glue2_search.py`)

* **One group S on both sides.** The Q side is rebuilt inside the same S as `lambda_p` (PSL₂(7) on P¹(F₇)), acting
  by conjugation on the 7 subgroups of one class of S₄. The two classes are the two identifications (outer
  automorphism). X′ is recomputed as the unique index-8 S-sublattice over 2A₆. The word map is checked to be a
  homomorphism.
* **Hom_S by Morita.** Hom_S(D_P, D_Q) = Hom_Hecke(D_P^y, D_Q^y), with Hecke operators u·s over the 20 double cosets.
  The congruences are solved by a Smith reduction over ℤ/8 (numpy); PARI's `matsolvemod` ran out of stack even on
  the reduced system.
  - On (5,0), match 0: D_P^y ≅ D_Q^y ≅ (ℤ/8)⁴(ℤ/2)⁸, and |Hom_S| = 2³⁶ for both S₄ classes.
* **Short vectors on both 2-duals.**
  - Q (rank 36): 504 vectors of norm < 2, 1.45·10⁶ of norm < 4, 5.9·10⁷ of norm < 5.
  - P (rank 48): 672, 3.0·10⁶ and 1.6·10⁸ respectively.

  So 2-coset minima are small, and the 2-glue (not the 7-glue) is the constraint that matters.
* **Search (`glue2_search.py`).** Minimal steps (stage-3 machinery) on L_P ⊕ L_Q.
  - The P-component of each step is prescribed. This is complete, because every 2-glue is the graph of an
    S-equivariant anti-isometry X̃, so it contains (a, X̃a) for any chosen a.
  - The step branches only over Q-images: at most 2⁶.
  - Further conditions: graph check, and LLL screen for norm ≤ 14.
  - `Node.op` is replaced by (V⁻¹XV)[idx, idx] mod 2, which is exact and agrees with the original.
* **First level, (5,0) match 0.**
  - S₄ class 1: the prescribed P-eigenvector has no Q-partner with the same Hecke eigenvalues, so this
    identification is **dead at once**.
  - S₄ class 0: 64 candidates, of which 63 are graph-type, and **all 63 pass** (LLL minimum 16).

  Early steps barely prune. At about 90 s per node (eigenspaces 68 s, rank-84 SNF 20 s), a depth-20 lattice search
  is not viable.
* **Next (design).** Work in the finite module, not the lattice.
  - Find a small set of generators of D_P^y as a Hecke module, and enumerate their images in D_Q^y subject to the
    linear (annihilator) and quadratic (b(v, sw), q(v)) conditions.
  - That lists all S-anti-isometries, probably 2^15–2^25 of them, reduced up to C(T)×Aut(W,M).
  - Screen each complete L₂ = L_P ⊕ L_Q + graph by LLL.
  - Only the survivors go on to the 7-glue, where the mixed (2,7) classes give strong pruning.

## 5g. 2-adic signature invariant (`psl2-7-qside/sigscreen.py`, `antiiso.py`)

* **Invariant.** The 2-glue is the graph of an S-equivariant anti-isometry X: D(L_P)₂ → D(L_Q)₂. Both are full,
  since |D_P|₂ = |D_Q|₂ and L is 2-unimodular. X maps y-fixed elements to y-fixed elements, and
  q(Xv) = −q(v) and b(Xv, s·Xv) = −b(v, s·v) for all s ∈ S. Since b(v, s·v) depends only on ⟨y⟩s⟨y⟩, the
  **signature** of v is sig(v) = (16q(v) mod 32, 16b(v, s·v) mod 16 for s ∈ DREPS). Its multiset over D^y must be
  the same for D_P and for −D_Q.
* **Implementation.** All of D^y is enumerated in chunks of 2²⁰ (|D^y| = 2²⁰ for (5,0)). The forms are
  16b(v, A_s v) = vᵀB₁₆A_s v mod 16, with no reduction needed because b(v, d_j g_j) ∈ ℤ, and B₁₆ is reduced mod 32.
  Matmuls are in float64 and exact, since all entries are < 32.
* **Validation.**
  - The values agree with a direct lattice computation (lift v to L^#, check y·v − v ∈ L, use the true group
    elements) on 60 of 60 random elements.
  - A float overflow in the first version changed one P hash (86 of 87 unchanged); fixed by reducing B₁₆ mod 32.
* **(5,0) match 0.**
  - P has 18 signature classes; −Q has 30, for both S₄ classes. 14 of the P signatures never occur on −Q.
  - The difference is at the double cosets of 23, 26, 29, 64, 65 and 77: there b(v, s·v) ∈ ½ℤ on P, while Q
    also takes ¼ and ¾.
  - The 2-torsion and 4-torsion subgroups do *not* separate the two sides; only the full D^y does.
  - For datum 4 the "P stays in ½ℤ" pattern fails, so there is no one-line theorem: the screen is the proof.
* **Result (complete for e ≤ 13).** The screen covers all 44,740 matches × 2 S₄ identifications = **89,480**,
  over 6,358 distinct Q sides, none deferred as too large, in about 3.5 h on 4 cores.
  **0 survive.**
  - The −Q sides give 464 signature classes.
  - All 95 L_P, including the 8 still unmatched, give 34 classes.
  - **The two sets are disjoint.** So no L_P can be 2-glued S-equivariantly to any L_Q from the e ≤ 13
    enumeration, under either identification.
* **What is still open for t = 6.**
  - Q sides whose W has e = 14 or 15. These are needed for the 8 unmatched L_P, and also for the matched ones
    through other (e, k) with the same |D_Q|₂.
  - The signature depends only on the 2-adic data (W ⊗ ℤ₂ ⊂ M ⊗ ℤ₂, β) and on the S₄ class, not on the global
    W. So a **local enumeration** of 2-adic pairs settles the whole character: rank-6 Jordan forms under the
    exponent bounds, × subspaces W/2M ⊂ M/2M with β(W, M) ⊂ ℤ, × 2 classes. It is finite, needs no minimum
    condition, and gives a superset of all global L_Q.
  - If none of these local classes is among the 34 P classes, t = 6 is dead.
* Data: `data_assembly/sigs_P.json`, `sigs_P_unmatched.json`, `sigs_Q.json` (hash per Q side and class),
  `sigscreen.json`.

## 5h. Local closure for t = 6 (`psl2-7-qside/locsig.py`)

* **Why local suffices.** The −Q signature depends only on the 2-adic pair (M ⊗ ℤ₂, β, W ⊗ ℤ₂) and the S₄ class.
  So it is enough to run over 2-adic types, with no minimum condition (a superset of all global L_Q, any e).
  Brute force over Jordan forms × subspaces would be 277,420 forms and 2.9·10⁸ (form, T) pairs (`locenum.py`),
  which is too many.
* **A tempting shortcut that is false.** Claim: "A6 ⊗ ℤ₂ = U ⊕ U′ via ℤ[(1+√−7)/2], so D_Q depends only on the
  group M^#/W." This is false: A6 ⊗ ℤ₂ is uniserial (§5a), the commutant is ℤ[√−7], and the global data has up
  to 60 classes per ords pattern.
* **Additivity (proved).** An orthogonal splitting of the pair (W ⊂ M) gives an S-stable splitting of L_Q. So
  D_Q^y = ⊕ D_i^y, the signature is additive, and the multiset of a sum is the convolution of the pieces'
  multisets.
  - Checked: direct = convolution on 3 random rank-6 sums and 6 pairs. One further sum fell outside the screen's
    range (exponent 16, D^y above the 2²⁴ cap).
* **Pieces.**
  - Rank 1: 2^a⟨u⟩, with W = 2M or W = M.
  - Rank 2: 2^aH and 2^aA with any T; 2^a⟨u⟩ ⊥ 2^b⟨v⟩ with T = ⟨e₁ + e₂⟩.
  - Scales a, b ≤ 4. 49 distinct even pieces per class; none gives an odd L_Q.
  - Dynamic programming to rank 6, pruning exponent > 3 and log₂|D| > 72: 6,745 states.
* **Result.** For each S₄ class there are **3,676 local −Q classes** on L_P patterns, and **none equals any of the
  34 P classes**.
* **Decomposition theorem (proved, `pairsplit.py`).** Every pair over ℤ₂ (M, γ = 2β integral, 2M ⊂ W ⊂ M,
  T = W/2M ⊂ rad(γ mod 2)) is an orthogonal sum of the pieces above. No mixed-scale piece is needed.

  *Proof.* Let 2^s be the smallest scale of M, V = M/2M, and B = (γ/2^s) mod 2, so B ≠ 0.
  1. **Splitting step.** If K ⊂ M has rank ≤ 2 and B|K̄ is nondegenerate, then K is 2^s-modular, so M = K ⊥ K^⊥.
     The projection π_K reduces mod 2 to the B-orthogonal projection π̄ onto K̄, which depends only on K̄.
     Since 2M ⊂ W, the condition W = (W ∩ K) ⊥ (W ∩ K^⊥) is equivalent to π̄(T) ⊂ T, i.e.
     T = (T ∩ K̄) ⊕ (T ∩ K̄^⊥).
  2. **Lemma: such a K̄ exists.**
     - (i) Some t ∈ T has B(t,t) = 1: take K̄ = ⟨t⟩.
     - (ii) T is isotropic but B|_T ≠ 0: take t, t′ ∈ T with B(t,t′) = 1, and K̄ = ⟨t, t′⟩ ⊂ T.
     - (iii) B|_T = 0 and some t ∈ T has B(t, ·) ≠ 0: take v with B(t,v) = 1 and K̄ = ⟨t, v⟩. Then
       π̄(x) = B(x,v)·t for x ∈ T.
     - (iv) B(T, V) = 0: any nondegenerate K̄ works, since π̄(T) = 0. This is always the case when s = 0,
       because T ⊂ rad.
  3. **Recursion.** K^⊥ is again such a pair of smaller rank: its T-part is T ∩ K̄^⊥, and its scales are ≥ s.
  4. **Piece types.**
     - Rank 1: 2^s⟨u⟩ with T-part 0, or K̄ when s ≥ 1.
     - Even planes (cases ii, iii with B(v,v) = 0, and iv): 2^sH or 2^sA with any T-part.
     - Odd planes arise only in case (iii) with B(v,v) = 1. Then T ∩ K̄ = ⟨t⟩ with t the isotropic vector of
       I₂ ≅ ⟨u⟩ ⊥ ⟨v⟩, i.e. T = ⟨e₁ + e₂⟩.
     - Scales are ≤ 4 by exp D(√2M) ≤ 2⁴. ∎

  *Machine check of the proof.* The algorithm implementing it, with exact 2-adic verification of
  modularity, projection integrality and π_K(W) ⊂ W at every step, was run on 300 random rank-6 pairs disguised
  by random unimodular changes of basis. Results:
  - Lemma cases used: (i) 387, (ii) 76, (iii) 111, (iv) 876.
  - Pieces: 1,100 rank-1, 323 even planes, 27 odd planes with the isotropic line, and nothing else.

  Earlier empirical checks agree with this: all 464 global classes are reproduced, and 160/160 random
  mixed-scale pairs land in the local set.
* **Conclusion: correction (30 Dec).**
  - **What was wrong.** The signature screen was complete only relative to the 95 L_P. Those come from the
    t = 6 datum list, which is **incomplete**: the exponent-8 runs for t = 6 covered only ρ ≤ 3 (PLAN_k0). So
    "unconditional" was wrong.
  - **What replaces it** (PLAN_nonEtype §1):
    1. **Theorem E2.** For a = 0, D(L_Q)₂ is 2-elementary. This is verified exactly by `psl2-7-qside/glue_exponent.py`.
    2. **Hermite.** E2 forces e − k ≤ 6, while Hermite forces e ≥ 9 and e ≥ 2k + 3. Together these leave only
       k = 3, e = 9.
    3. **Emptiness.** No rank-6 W with min 8 and det 2⁹·27 exists (§5b).
  - So t = 6 is excluded with **no datum list and no L_P list**.
  - The same argument excludes t = 2, 3 and 4.
  - The signature machinery (§5g, §5h) stays valid as a tool, but it is no longer needed for k = 0.
  - E2 also shows that none of the 95 stored L_P, whose D₂ has exponent 8, can occur at all.

## 6. Steps, in order

1. **(done, §5a)** Verify the V₆ lattice types at 2, 3 and 7 explicitly (A₆, A₆*, X′, …), and the L_Q normal form (C10–C13),
   by computing the S-sublattices of A₆*/7A₆ and A₆*/2A₆.
2. **(coarse part done, §5a; next: the full quadratic S-module)** For the 95 t = 6 candidates: compute D(L_P)₂ and D(L_P)₇ as S-modules with forms, and group them by invariants.
3. From step 2, derive the genus or genera of W, and enumerate W with min ≥ 8 (rank 6).
4. Assembly and minimum checks.
5. If (6,0,6,6,0) gives no lattice, repeat for the next character with the smallest Q side, using a guided stage-3
   search.
