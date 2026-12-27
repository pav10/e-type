# k = 0: complete enumeration of the data (design and status)

Setting: y = 1, character (t, 0, t, 12 − t, 0). A datum is T = 8E − 1 on K (Coxeter–Todd, row convention), with E the
orthogonal projection onto U₁ = N₁ ⊗ Q, 8E ∈ End(K), and q(x) = 7|x|² − (x, Tx) ≥ 8 off N₁. Data are taken up to
Aut(K) (|Aut K| = 78 382 080). Only t ∈ {2, 3, 4, 6} are open (the other t were excluded earlier).

## 1. Reformulation

* σ = 2E − 1 is an involutive isometry of V = K ⊗ Q with 4σ = T − 3 integral.
* N₁ = K ∩ U₁, N₇ = K ∩ U₁^⊥. Γ = K/(N₁ ⊕ N₇) is a 2-group (8K ⊂ N₁ ⊕ N₇) of exponent ≤ 8.
  - Γ embeds in disc(N₁) and in disc(N₇), so rank Γ ≤ min(t, 12 − t). For t = 3 that is rank ≤ 3.
* Exponent strata:
  - exp Γ ≤ 2 ⇔ σ ∈ Aut(K);
  - exp Γ ≤ 4 ⇔ 2σ is integral;
  - exp Γ = 8 ⇔ F = 8E has an odd entry.

## 2. Exponent 2: involutions of Aut(K) — done (`k0_exp2.g`, `k0_exp2.py`, `data_k0/exp2.json`)

There are 11 classes of involutions in Aut(K). Their traces are −12, 0, 0, 4, −4, −8, 8, 0, 0, 0, 0, so t = 0, 6, 6,
8, 4, 2, 10, 6, 6, 6, 6.

* There is no class with t = 3.
* t = 2 and t = 4 each have one class, with q = 24 and q = 16, and **both survive stage 2**.
* All five t = 6 classes die (a short vector on the primal or the dual side).

## 3. Exponent 4: Kneser neighbours of K isometric to K — done for r ≤ 3, running for r = 4–6

**Lemma A.** Suppose 2σ is integral and σ ∉ Aut K. Put K′ = σK and M = K ∩ K′. Then:

* K′ is an even lattice isometric to K, with 2K ⊂ M;
* K/M ≅ (Z/2)^r with r = rank 2Γ ≤ min(t, d);
* the image W of 2K′ in K/2K is a totally singular r-space (the norms of its lifts are ≡ 0 mod 8);
* M = K^W = {y : (y, W) even}, and 2K′ = 2M + ⟨W̃⟩ for an even lift W̃ of W;
* σ is an involution of Aut(M) swapping K and K′.

Conversely, every involution g ∈ Aut(M) with gK = K′ gives a datum with 2σ integral.

Proof sketch. 2K′ ⊂ K. K′ is integral, so (M, W) ⊂ 2Z, hence M ⊂ K^W. The two have the same index 2^r, because the
form is nondegenerate on K/2K (det 3⁶ is odd). The lifts mod 2M are W + 2·a·U, where U is a dual basis of K/M and
a ∈ F₂^{r×r}. Evenness fixes the diagonal of a and the symmetric part a + aᵀ, which leaves 2^{r(r−1)/2} lifts.
Equivalence: (K, σ) ≅ (K′, σ) via σ, and (K, σ) ≅ (K, hσh⁻¹) for h ∈ Stab_{Aut M}{K, K′}. So W can be taken up to
Aut(K), and σ up to conjugation by that stabiliser.

**Algorithm (`k0_ts_orbits.g`, `k0_neighbour.py`, `k0_exp4.py`).**

1. Find the Aut(K)-orbits of totally singular subspaces of K/2K, using GAP on the 2079 singular points with a
   stabiliser tree. Dims 1–6 have 2, 9, 19, 33, 22 and 13 orbits; their orbit sizes add up to 2079, 365 211,
   7 043 355, 16 434 495, 4 771 305 and 151 470.
2. For each orbit representative W and each even lift, build K′.
   - Keep K′ only if it has no norm-2 vector and pari `qfisom(K, K′)` succeeds.
3. Find the involutions of Aut(M) that swap K and K′.
   - If |Aut M| ≤ 5·10⁵: enumerate the group by closure in numpy, then reduce by conjugation under random elements
     of Stab(K) ∩ Stab(K′). Using a subgroup keeps the list complete.
   - Otherwise: GAP, with a faithful permutation action on the short vectors of M. Compute H = Stab{K, K′} and take
     the H-classes of involutions swapping K and K′.
   - On two test cases the two routes gave the same data.
4. Set T = 4σ + 3. Check that T is B-symmetric and that (T − 7)(T + 1) = 0, then run q and the stage-2 verdict.

**Results** (`data_k0/exp4_r*.json`, `log_k0_exp4_r*.txt`):

| r | W orbits | lifts | K′ ≅ K | q ≥ 8 records (t: dead / survive) |
|---|---|---|---|---|
| 1 | 2 | 2 | 1 | t=3: 2/0 (also t=1, 5, 7) |
| 2 | 9 | 18 | 7 | t=2: 3/**2**, t=4: 15/0, t=6: 8/**1** (also t=8) |
| 3 | 19 | 152 | 21 | t=3: 36/0 (also t=5, 7) |
| 4–6 | 33 / 22 / 13 | | | running (needed only for t = 4, 6) |

* **t = 3, exponent ≤ 4: every datum dies** (r = 1: 2 data; r = 2: none with t = 3; r = 3: 36 data).
* **New: a t = 6 datum with q = 12 survives stage 2** (r = 2, W5, lift (1)). So (6,0,6,6,0) cannot be excluded
  at stage 2. It goes forward to stage 3 together with the t = 2 and t = 4 survivors.
* The sampled 300-frame pilot for t = 3 (`k0_frames.py`, scratch) agrees: no frame survives.

## 4. Exponent 8: reduction to exponent ≤ 4 on a 2-neighbour in the genus of K (implemented, running)

**Lemma B.** Let F = 8E and let F̄ be F mod 2 on K/2K. Then:

* F̄² = 0 and F̄ is self-adjoint, so W₁ = im F̄ is totally isotropic, with dim ρ ≤ min(t, d). In fact
  (Fx, Fx) = 8(x, Fx), so the norms of the lifts are ≡ 0 mod 16.
* X := ker F̄ + ½FK is an even lattice in the genus of K. It is a ρ-step 2-neighbour of K, with K ∩ X = ker F̄.
* On X, 4E is integral: 4E·y = Fy/2 ∈ ker F̄ for y ∈ ker F̄, and 4E·(Fx/2) = 4·(Fx/2). So (X, E) is a datum of
  exponent ≤ 4 on X with the same U₁, the same t, and Γ_X of rank ≤ min(t, d).
* Conversely, K is a 2-neighbour of X determined by a totally singular U′ ⊂ X/2X of dim ρ, with U′ ⊂ ker(4E mod 2)
  (because FK ⊂ 2X).

So the exponent-8 data on K are the 2-neighbours (≅ K) of the exponent-≤4 data on the classes X of genus(K). Steps:

1. Find the classes of genus(K) by 2-neighbour closure from K, using the line-neighbours of each class and qfisom.
   The 2-neighbour graph is connected because 2 ∤ det and the rank is ≥ 3. The class with 12 roots found in §3
   (the norm-8 line) is already one non-K class.
2. For each class X ≇ K: Aut(X) involutions, plus r-neighbour involutions with r ≤ 3 (for t = 3), using the §2–§3
   code with X's Gram matrix. For X ≅ K the lists of §2–§3 are already complete. Keep all records, because the
   q-filter refers to K, not X.
3. For each X-datum with t = 3: take the totally singular U′ ⊂ ker(4E mod 2) of dim ρ ≤ 3 up to C_{Aut X}(σ_X), and
   their even lifts. Build K, then keep it if K ≅ K₁₂, F̄_K ≠ 0 and q ≥ 8. Then run the stage-2 verdict.

Cost estimate: the number of X-data is about the size of §3 (tens per class). Step 3 has at most a few times 10⁵
subspaces per datum before reduction. Each K candidate is a cheap root test plus one qfisom. That is hours, not days.

**Implementation** (`k0_genus.py`, `k0_exp8.py`, log `log_k0_exp8.txt`):

* genus(K) has 10 classes, closed under all line-neighbours (`data_k0/genus.json`).
  - Root counts: 0 (K), 12, 36 (A₂⁶), 24, 18, 36, 60, 36, 42, 72 (E₆ ⊕ √3E₆*).
  - |Aut| = 78 382 080, 2 949 120, 2 149 908 480, 2 654 208, 3 359 232, 63 700 992, 1 061 683 200, 24 883 200,
    50 803 200, 10 749 542 400.
* K is the only root-free class. So a root-free 2-neighbour K~ is automatically ≅ K, and qfisom is used only to
  transport T into the coordinates of `gram.json`.
* Pruning: no root of X and no x with 0 < q(x) < 8 (mod N₁) may lie in X^U ⊂ K~.
* Symmetry: U is reduced by the centraliser C = Aut(X) ∩ Aut((T+1)G), found with pari `qfauto([G, A])`. K~-data are
  merged by `qfisom([B, (T+1)B], ...)` before the verdict, so each Aut(K)-class is judged once.
* Class 0 (X ≅ K) has 56 t = 3 X-data, at about 2 min each.

**Scope of the exponent-8 runs** (decided 27 Dec):

* ρ = rank 4Γ, the number of Z/8 factors of Γ. That is because K/ker F̄ ≅ Γ/Γ[4].
* t = 3 and t = 2: ρ ≤ min(t, d) ≤ 3, and the X-side r ≤ min(t, d). These runs are **complete**.
* t = 4 and t = 6: rank and Hermite only give ρ ≤ 4:
  - t = 6: det N₁ ≤ 729·γ₆⁶ = 15 552, so |Γ| ≤ 2¹³;
  - t = 4: det N₁ ≤ 729·γ₈⁸ = 186 624.

  The runs use ρ ≤ 3 and X-side r ≤ 3 and are **partial**. Every survivor they find is genuine. What is missing is
  ρ = 4, and X-side r = 4 (t = 4) or r = 4–6 (t = 6) on the 9 classes X ≇ K. Neither t is an exclusion target at
  stage 2, so this matters only if a later stage needs complete lists.
* Logs: `log_k0_exp8.txt` (t = 3), `log_k0_exp8_t2.txt`, `log_k0_exp8_t4.txt`, `log_k0_exp8_t6.txt`. Each finished
  genus class writes `data_k0/exp8[_t<t>]_X<i>.json`, and reruns skip classes that are done.

## 5. Consequence

* **27 Dec, exponent 8, t = 3: two surviving classes.** Both come from genus class 1 (12 roots), from its first X-datum
  (an involution of Aut X).
  - They have q = 14 and q = 11, det N₁ = 128 and 512, and v₇ = 3.
  - Exact checks pass:
    - the axioms hold, and t = 3 with exponent 8;
    - no x has 0 < q(x) ≤ 7: exact qfminim on the rank-9 quotient form, whose minima are 14 and 11;
    - neither Λ_P nor √3(Λ_P* ∩ ⅓Λ_P) has a vector of norm ≤ 14.
  - So **(3,0,3,9,0) is not excluded at stage 2**, and all four k = 0 characters (t = 2, 3, 4, 6) go on to stage 3.
* Class 0 (X ≅ K) gave 54 164 K~ ≅ K with q ≥ 8 in 35 923 cases, forming 26 Aut(K)-classes, all dead.
* The searches continue to complete the survivor lists (complete for t = 2 and 3; ρ ≤ 3 for t = 4 and 6).
  `k0_final.py` merges all records into Aut(K)-classes (`data_k0/k0_classes.json`).
