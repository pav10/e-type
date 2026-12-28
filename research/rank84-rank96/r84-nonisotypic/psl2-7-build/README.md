# PSL₂(7) construction, stage 2: the principal-block lattice Λ_P = ℤS·F

This is stage 2 of the plan in PLAN §8.45. Stage 1 is step B in `../psl2-7-operator/`.

**What Λ_P is.** Write F = L^P = √7·K, with K the Coxeter–Todd lattice. A datum (y, T) on K, with T = 7π_F w|_F,
determines the Gram matrix of the 24 translates gF (one for each coset gP). For h = g⁻¹g′ the block is:

* 7·G·Yⁱ if h ∈ P yⁱ P;
* (Y⁻ⁱ)ᵀ G T if h ∈ P yⁱ w P.

These are well defined because Y T Y = T. The translates span Λ_P ⊂ L, of rank t + 7d + 8k. That is the part of L
in the principal 3-block {χ₁, χ₇, χ₈}. Any vector of norm < 16 in Λ_P kills the datum.

**Code.** `lambda_p.py` builds the Gram matrix, using S acting on P¹(𝔽₇), and extracts a basis with `qflllgram`.
`run_aut.py` runs it on the Aut(K)-involution data of step B (`aut_pairs.json`, T = c(3+y) + 1 + y + y²) for the
triples of the 53 surviving characters (`result_aut.json`). `deep.py` counts the vectors of norm ≤ 14 exactly with
`qfminim` and finds the exact minimum (`result_deep.json`, about 10 s per datum).

**Consistency.** For all 50 data, the 288 × 288 Gram matrix is positive semidefinite, even, and of rank exactly
t + 7d + 8k.

## Results (Aut(K)-involution data only; these are samples, not complete enumerations)

| triple (t,d,k) | rank Λ_P | data | killed by LLL (norm 8 or 12) | exact min ≥ 16 |
|---|---:|---:|---:|---|
| (2,10,0) | 72 | 1 | 0 | datum 7: min 28 (6006 vectors at most 28) |
| (4,8,0) | 60 | 1 | 0 | datum 9: min 24 |
| (6,6,0) | 48 | 6 | 5 | datum 5: min 24 |
| (0,8,2) | 72 | 1 | 0 | datum 50: min 16 (126 vectors) |
| (2,6,2) | 60 | 1 | 0 | datum 48: min 16 (126) |
| (4,4,2) | 48 | 8 | 8 | none |
| (6,2,2) | 36 | 1 | 1 | none |
| (3,3,3) | 48 | 4 | 4 | none |
| (0,4,4) | 60 | 2 | 0 | data 29, 53: min 16 (2016, 252) |
| (2,2,4) | 48 | 16 | 14 (datum 25 by exact count: 504 vectors of norm ≤ 14) | datum 22: min 16 (2016) |
| (4,0,4) | 36 | 2 | 2 | none |
| (1,1,5) | 48 | 6 | 6 | none |
| (0,0,6) | 48 | 9 | 8 | datum 12: min 16 (11 340) |

So 9 data in 8 triples give principal-block lattices with minimum ≥ 16. These are the first explicit partial
lattices for the PSL₂(7) characters. A killed datum does not exclude its triple, because the data here are only
samples.

## Stage 0 of the stage 3/4 plan: invariants, dual test, four exclusions (`invariants.py`)

This implements B0 of `PLAN_stage34.md`, verified independently here.
* **Inputs.** All 63 Aut(K)-involution pairs, with y and y⁻¹ and both orders T₁ = c(3+y) + 1 + y + y² and
  T₂ = (3+y)c + 1 + y + y²: 252 data in total (`result_invariants.json`, `log_invariants.txt`).
* **Invariants.** On every datum: rank Λ_P = t + 7d + 8k; det Λ_P involves only the primes 2, 3, 7. With a read off
  directly from T(R) = (3+y^(±1))R, the formula v₇(det Λ_P) = t + 5k − 2a holds in all 252 cases, and
  v₃(det Λ_P) = 6 + 6j with j an integer. **So a datum fixes the character (t, a, t+k−a, d, k), not only the triple.**
  T₁ gives a = 0 and T₂ gives a = k, so the samples in the table above only ever covered a = 0.
* **Dual test.** The lattice √3(Λ_P* ∩ ⅓Λ_P) lies in √3 L*, so it needs minimum ≥ 16. Proof: let x lie in that
  lattice and l ∈ L, with V_P-component l_P ∈ π_P(L). Then (x, l) = (x, l_P).
  - At 3, Λ_P ⊗ ℤ₃ = e_P L₃ = π_P(L) ⊗ ℤ₃. This holds because ℤ₃Sε = Ind_P^S ℤ₃ = P(1) + P(7) generates the
    principal 3-block, so I·L₃ = e_P L₃. Hence (x, l_P) ∈ ℤ₃.
  - Away from 3, x ∈ ⅓Λ_P and l_P ∈ L_P^#, so (x, l_P) ∈ ⅓ℤ, which is integral there.
  - Hence x ∈ L*.
* **Completeness for a ∈ {0, k} with t = 0 or d = 0** (A7, re-derived here).
  - If T(R) = (3+y)R, then c = (3+y)⁻¹T is an isometric involution of R with cy = y⁻¹c. Indeed c² = 7/((3+y)(3+y⁻¹))
    = 1, and (cx, cx) = (x, T²x)/7.
  - The pair (−1 on N, c) preserves the glue K/(N+R) when t = 0, and (+1, c) does when d = 0: the image of the glue
    map is y-fixed, and T ≡ (T_N, yc) mod 3. So c ∈ Aut(K).
  - `aut_pairs.g` lists every class of y and every N(⟨y⟩)-class of involutions inverting y. Conjugating by an element
    that inverts y turns (y, c) into (y⁻¹, c), and both orientations are run. So the list is complete for these
    characters.
* **Result.**
  - (0,6,0,0,6) and (0,0,6,0,6): all 18 data of each have a vector of norm ≤ 14 in Λ_P or on the dual side.
    **Excluded.**
  - (0,5,0,2,5) and (2,5,2,0,5): no involution of Aut(K) inverting the k = 5 element of order 3 acts as ∓1 on N.
    **Excluded.**
  - **PSL₂(7): 53 → 49.** PGL₂(7): 184 → 171 (13 restrict to these four). U₃(3) and U₃(3).2 are unchanged.
* **Survivors** (exact: no vector of norm ≤ 14 on either side). Complete lists: (0,2,0,8,2) and (0,0,2,8,2) from
  datum 50; (0,4,0,4,4) and (0,0,4,4,4) from data 29 and 53. Samples only: (2,0,2,10,0) from 7, (4,0,4,8,0) from 9,
  (2,0,4,6,2) and (2,2,2,6,2) from 48, (4,0,6,4,2) from 49, (2,0,6,2,4) from 25 and 52. Data 5, 12 and 22 from the
  table above fail the dual test.

## Stage 1 (first part): complete lists for k = 3 and k = 4 (`../psl2-7-operator/stage1.py`)

* **Method.** For a fixed y in each class with the right k, all glued operators with q ≥ 8 on N and on R are
  generated with the step-B enumerators. Every class of order 3 in Aut(K) is real, so one y per class covers every
  datum up to isometry. The operators are then reduced to orbits under C_Aut(K)(y) (`centralizer.g`, now for
  classes 2–6). The script asserts that the operator set is closed under the generators, and the orbit sizes add up
  to the totals. Each orbit representative gets q on K, its character (via v₇), and the primal and dual Λ_P tests.
  Output: `../psl2-7-operator/data_complete/k<k>_c<class>_t<t>.json` (each representative T, orbit size, verdict);
  logs `log_stage1_k3.txt`, `log_stage1_k4c2.txt`, `log_stage1_k4c5.txt`.
* **Orbit counts.**
  - k = 3 (class 6, |C(y)| = 69 984): t = 2 and 3 have 24 and 48 orbits.
  - k = 4 (class 2, |C(y)| = 7776, and class 5, |C(y)| = 648): 47, 392, 486, 98 and 47 orbits for t = 0..4 in class
    2, and similarly for class 5.
* **Excluded** (complete list, every datum has a vector of norm ≤ 14 in Λ_P or on the dual side). Five of the t = 3
  orbits at k = 3 die only by the dual test.
  - k = 3: (3,0,6,3,3), (3,2,4,3,3), (3,3,3,3,3), (2,1,4,4,3), (2,2,3,4,3), (2,3,2,4,3). This covers every character
    of the triples (2,4,3) and (3,3,3).
  - k = 4: (4,2,6,0,4), (3,1,6,1,4), (3,3,4,1,4), (2,3,3,2,4), (2,4,2,2,4), (1,3,2,3,4).
* **Surviving k = 4 characters** (number of surviving orbits): (0,2,2,4,4) 25, (2,2,4,2,4) 17, (1,2,3,3,4) 14,
  (1,1,4,3,4) 6, (0,1,3,4,4) 4, (0,0,4,4,4) 2, (0,4,0,4,4) 2, (2,0,6,2,4) 2.
* **Counts.** PSL₂(7): 49 → 37. PGL₂(7): 171 → 124. U₃(3): rows 3, 5, 9 and 18 of `remaining.json` restrict to
  excluded characters, so 14 → 10. U₃(3).2: the mixed rows 55, 58, 60, 61, 99, 103, 105 and 106 lie over them, so
  21 → 13 (plus the 5 isotypic rows).

## Stage 1 (second part): k = 5, k = 2 (t = 6), k = 6 class 1

* **k = 5** (`../psl2-7-operator/stage1_k5b.py`, log `log_stage1_k5b.txt`).
  - Method: every C(y)-orbit of data contains a member whose Lagrangian is one of the 394 C(y)-orbit representatives
    from `k5_orbits.py`. Operators with a fixed representative Lagrangian are reduced by its full stabiliser in C(y),
    with C(y) enumerated explicitly (11 664 elements). Closure under the stabiliser is asserted.
  - t = 0, 1, 2 give 84, 688 and 84 orbits.
  - Survivors: (0,2,3,2,5) with 2 orbits and (1,2,4,1,5) with 6.
  - **Excluded:** (0,1,4,2,5), (0,3,2,2,5), (1,0,6,1,5), (1,3,3,1,5), (1,4,2,1,5), (2,1,6,0,5), (2,3,4,0,5). This
    covers every character of the triple (2,0,5).
* **k = 2** (`stage1_k2.py`).
  - Method: T_N comes from `open_k2.py` seeds, which are complete up to C(y). Two cases are new, each with a
    rigorous seed bound:
    - t = 4: seed in N₁ of norm ≤ 10, since det N₁ ≤ 4·3⁶;
    - t = 2: seed in N₇ of norm ≤ 10, since |Γ| ≤ 64 and det N₇ ≤ 64·3⁶.
  - The glued operators with q ≥ 8 are reduced to C(y)-orbits by a canonical form: the least conjugate over all
    23 328 elements of C(y).
  - t = 6 has 5 orbits (`log_stage1_k2_t6.txt`), and all die. **(6,2,6,2,2) is excluded.**
  - t = 2, 4, 1, 5, 3 are running.
* **k = 6** (`stage1_k6.py`).
  - Method:
    - Orbits of C(y) on the subspaces A ⊂ U_π ≅ F₇⁶ are found by a vectorised breadth-first search; the orbit
      sizes add up to the Gaussian binomials.
    - A4 gives a = 6 − dim A, which every record confirms. So dims 2, 3 and 4 cover a = 4, 3, 2; the other
      dims give characters that are already excluded.
    - For each orbit representative, `enum_TR` lists the operators. They are reduced by a subgroup of Stab(A)
      generated by random Schreier generators taken from the search tree. Any subgroup keeps the list complete.
  - Speed-up: `enum_TR` now uses forward checking. The counts are unchanged (6048 for k = 3, 156 for k = 2, and
    3888 and 2160 on k = 6 tests), and it runs about 18× faster.
  - Class 1 (|C(y)| = 39 191 040; 26 + 54 + 26 subspace orbits): 696 records. Survivors are (0,3,3,0,6) with 4
    and (0,2,4,0,6) with 1; (0,4,2,0,6) has none in this class.
  - Class 7 (|C(y)| = 139 968; 527 + 2574 + 527 orbits) is running.
* **Counts so far.** PSL₂(7): 37 → 29. PGL₂(7): 124 → 106. U₃(3): rows 4 and 7 go, so 10 → 8 (remaining rows 6, 8, 10,
  12, 14, 16, 17, 19). U₃(3).2: the cyclic-extension rows 69, 74, 77, 124, 127 and 128 (over row 4) go. Of the 31
  rows of `cyclic-results.json`, 8 remain (223–230), all over surviving U₃(3) rows.
* **k = 0** (design and status in `PLAN_k0.md`). The data are stratified by the exponent of Γ = K/(N₁ ⊕ N₇).
  - Exponent 2 (involutions of Aut K, 11 classes): complete. Survivors: t = 2 ×1 and t = 4 ×1. No class has t = 3.
  - Exponent 4 (Kneser r-neighbours K′ ≅ K, involutions of Aut(K ∩ K′) swapping them): complete for r ≤ 3.
    - Every t = 3 datum dies.
    - A new t = 6 datum (q = 12) survives, so (6,0,6,6,0) stays open.
    - r = 4–6 are running.
  - Exponent 8: reduced (Lemma B) to exponent ≤ 4 data on 2-neighbours X in the genus of K (10 classes).
    - Two t = 3 data (q = 14 and 11) survive. So **(3,0,3,9,0) survives stage 2**, and all four k = 0 characters
      stay open.
    - The t = 2 run is complete. The t = 3 run is in progress, and t = 4 and 6 are partial (ρ ≤ 3).

## Stage 3 (pilot, k = 0): overlattices L_P of Λ_P (`stage3.py`, `data_stage3/`)

* **Reduction.** 7 is a unit at 2, so ε = N_P/7 ∈ ℤ₂S is an idempotent and εL_P = F = √7K is fixed by the datum.
  - So εD = 0 for D = (Λ_P*/Λ_P)₂. All composition factors of D, and of every glue module, are 3 or 3̄: the
    F₂S-simples 1 and 8 have P-fixed vectors, so they cannot occur.
  - h = (1+y+y²)/3·(1−ε) is a full idempotent for such modules. So S-submodules of D correspond to Hecke-submodules
    of D^y. The Hecke algebra is spanned by the 20 double cosets ⟨y⟩s⟨y⟩.
  - A minimal step L′ → L′ + ℤS·v uses a joint Hecke eigenvector v ∈ (D^y)[2] with q(v) = 0 and b(v, sv) = 0.
    Pruning: even and minimum ≥ 16. Report L′ when log₂|D(L′)| ≤ 18a + 12b (A8).
  - Search: depth-first, deduplicated by HNF up to the centraliser C(T) = Stab_{Aut K}(T), which acts on Λ_P and
    commutes with S.
* **k = 0 survivor classes** (`k0_final.py` → `data_k0/k0_classes.json`): t = 2: 21, t = 3: 2, t = 4: 8, t = 6: 2.
* **t = 6: complete.** Datum 4 (q = 12, |C(T)| = 6912) has 90 candidate L_P up to C(T); datum 5 (q = 8, |C(T)| = 288)
  has 5.
* **Branching.**
  - Each node has a socle (D^y)[2] that splits into a 3-part and a 3̄-part (for the t = 3 datum, 7 + 7 dimensions).
  - At the root nearly every line is isotropic: 254 of 254 for t = 3, and 126 for t = 4 and t = 6.
  - Roughly 10–25 % of the children have a vector of norm ≤ 14.
* **Depth needed.** Index ≥ 2^((log₂|D(Λ_P)| − bound)/2):
  - t = 6: 6 bits, 2 Hecke steps;
  - t = 4: 18–36 bits, 6–12 steps;
  - t = 3: 42 bits, 14 steps;
  - t = 2: 60 bits, 20 steps.
  At about 2 s per child, plain depth-first search is infeasible beyond t = 6. A rank-d reformulation (multiplicity
  lattices N_h over the S-lattice types of V₇, A9) or a direct construction of the maximal isotropic submodules is
  needed.

## Next

1. Data for the other 9 surviving triples: (3,9,0), (1,7,2), (3,5,2), (5,3,2), (2,4,3), (1,3,4), (3,1,4), (0,2,5),
   (2,0,5). This needs the step-B searches to store example operators. Complete lists up to C(y) would allow
   exclusions by stage 2.
2. Stage 3/4: add the χ₆ part (S₄ fixed lattice) and the χ₃ + χ̄₃ part (Hermitian ℤ[(1+√−7)/2]-lattice) to a surviving
   Λ_P, glue, and test 3-modularity and minimum 16.

## Reproduction

```bash
python3 run_aut.py     # result_aut.json (about 2 min)
python3 deep.py 22     # one datum; result in deep_22.json (gathered into result_deep.json)
python3 invariants.py  # stage 0: result_invariants.json, log_invariants.txt (about 15 min)
```
