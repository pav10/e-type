# PSL₂(7), step B: the compressed operator on Coxeter–Todd

Setting (PLAN §8.45–8.47). L is a rank-84 3-modular lattice of minimum 16 on which S = PSL₂(7) acts with
rational character χ₁ᵗ + (χ₃+χ̄₃)ᵃ + χ₆ᵇ + χ₇ᵈ + χ₈ᵏ, t + d + 2k = 12. With P a Sylow 7-subgroup and B = N(P) = 7:3,
F = L^P = √7·K, where K is the Coxeter–Todd lattice. Let y ∈ B have order 3 and let w ∉ B. The compressed operator
T = 7·π_F·w restricted to F, read on K, has these properties:

* T is integral and self-adjoint, and T·y = y⁻¹·T.
* On N = K^y (rank 12 − 2k), T = 8E − 1 with E a projection of rank t. So T = 7 on rank t and −1 on rank d.
* On R = K ∩ ker(1 + y + y²) (rank 2k), T² = 7.
* q(x) = 7|x|² − (x, Tx) ≥ 8 for every x ∈ K outside the 7-eigenspace. For such x and f = √7·x we have
  wf ≠ f, f − wf ∈ L, and |f − wf|² = 2q(x) ≥ 16.

**Step B asks for which triples (t, d, k) such a T exists.** No T means no lattice L with any character
of that triple.

## Result

| k | triples (t, d, k) | operator with q ≥ 8 | how decided |
|---|---|---|---|
| 0 | (0,12,0) (2,10,0) (4,8,0) (6,6,0) | exists | Aut(K) involutions (`aut_involutions.py`); T = −1 for t = 0 |
| 0 | (3,9,0) (5,7,0) | **open** | not searched (T = 8E − 1 on all of K, rank 12) |
| 2 | (0,8,2) (2,6,2) (4,4,2) | exists | Aut(K) involutions |
| 2 | (1,7,2) (3,5,2) (5,3,2) (6,2,2) | **open** | row search infeasible: N has rank 8, 449 388 candidate rows of norm 64 and more than 10 s per first row even with q-pruning |
| 3 | (2,4,3) (3,3,3) | exists | complete search |
| 3 | **(0,6,3) (1,5,3) (5,1,3) (6,0,3)** | **no integral T at all** | complete search |
| 3 | **(4,2,3)** | **integral T exist; none has q ≥ 8** | complete search |
| 4 | all five | exists | complete search, both classes of y |
| 5 | all three | exists | t = 1 complete search; t = 0, 2 by orbit reduction (`k5_orbits.py`) |
| 6 | (0,0,6) | exists | Aut(K) involutions |

**Five triples are excluded, all with k = 3.** They carry 14 of the 92 PSL₂(7) characters left after Lemma G
(§8.47): (0,6,3) 4, (1,5,3) 4, (4,2,3) 3, (5,1,3) 2, (6,0,3) 1. So 92 → 78.

**Consequences.**
* U₃(3): 6 of the 22 survivors of `../u3-3/lattice-tests/remaining.json` restrict to excluded triples: rows 1, 11,
  13, 15, 20 and 21, restricting to (4,2,3), (1,5,3), (1,5,3), (0,6,3), (1,5,3), (1,5,3). The restriction was
  computed with CTblLib and is the same under both class fusions of L₃(2) into U₃(3). So 22 → 16.
* U₃(3).2: rows 21, 24, 28 and 30 restrict to U₃(3) row 1, so 30 mixed rows → 26 (plus the 5 isotypic rows).

## Method (complete enumeration per class of y)

`classes.json` lists one representative of each of the 7 classes of elements of order 3 in Aut(K) (`verify_classes.g`
checks this; all 7 are real). There is one class for each k ∈ {2, 3, 5}, two for k = 4 and two for k = 6.
The trace of y on K is 12 − 3k, so k fixes the class except when k = 4 or k = 6.

1. **T_N.** X = T_N − 3 is integral and self-adjoint on N with X² = 16. Its rows are vectors of norm 16·G_ii, found
   by backtracking with vectorised constraint filters. The count is complete; t is read off the trace.
2. **T_R.** T_R is a semilinear (T y = y⁻¹ T), self-adjoint similitude of factor 7 on R. Its image
   S = T(R) satisfies 7R ⊂ S ⊂ R, and S/7R is a Lagrangian in R/7R that splits along U_π ⊕ U_π̄ (π = 3 + ω).
   Hence S is fixed by a subspace A ⊂ F₇ᵏ: 116, 3652 and 285 704 subspaces for k = 3, 4, 5.
   For each S with min S = 7·min R, the operators R → S are found by backtracking over a Z[ω]-basis.
3. **Glue.** K/(N ⊕ R) is 3-elementary of order 9 or 81. T_N ⊕ T_R is integral on K iff the two actions on the glue
   agree; both sides are hashed on that action. The glued T is then checked in full: integral, self-adjoint,
   T y = y⁻¹ T, and the minimum of q on K modulo the 7-eigenspace.
4. **q ≥ 8.** The minimum of q on N, on R and on K is computed with PARI (qflllgram flag 4, then qfminim).

## Independent checks (`check_k3.py` → `check_k3.log`)

* A direct search over vectors of R, without the Lagrangian parametrisation, gives the same 6048 operators T_R for k = 3.
* For t = 0 and 6, (−1 or 7 on N) ⊕ T_R is non-integral on K for all 6048 T_R. This uses explicit matrix products.
* For all t: hashing C⁻¹·D·C mod 3, independently of the glue code, gives integral glued operators only for t = 2, 3, 4
  (816 480, 9 688 896 and 816 480).
* For t = 4: each of the 1620 operators T_N that glue has an explicit n ∈ N with 0 < q(n) ≤ 6.
* The pruned run (`--prune`) reproduces the unpruned q ≥ 8 sets for k = 3 and k = 4.
* Before the operator search, a moment test was run: the minimal vectors of K and its norm-6 shell are spherical
  4-designs, which fixes the first two moments of (x, Tx). The resulting integer programme has solutions for all
  29 triples, so this test excludes nothing.

## Files and how to run

```
python3 operator_search.py 3            # k = 3, about 6 min: log_k3.txt
python3 operator_search.py 3 --noq      # integrality only: log_k3_noq.txt
python3 operator_search.py 4            # both k = 4 classes, about 3 min: log_k4.txt
python3 k5_orbits.py                    # k = 5, t = 0 and 2, orbit reduction, about 2 min: log_k5_orbits.txt
python3 check_k3.py                     # independent checks: check_k3.log
python3 aut_involutions.py              # Aut(K) involutions: log_aut.txt
gap -q -b verify_classes.g < /dev/null  # verify_classes.log
gap -q -b centralizer.g < /dev/null     # centralizer_3.json (C(y) for k = 5, order 11 664)
gap -q -b aut_pairs.g < /dev/null       # aut_pairs_raw.json (GAP line breaks); aut_pairs.json is the same data
```

`gram.json` is the Gram matrix B of `../psl2-7/ct.g`. Python needs numpy and cypari2. Conventions: row vectors,
x ↦ x·M.

**Open:** k = 0 with t = 3, 5 and k = 2 with t = 1, 3, 5, 6, all outside the 13 priority triples.
No Aut(K) involution gives them: the Aut(K) involutions have trace ≡ 0 mod 4, which forces t to be even.
A feasible route is to enumerate the small-rank sublattice N₁ or N₇ instead of rows of T. The glue
N/(N₁ ⊕ N₇) is a 2-group of exponent at most 8, and q ≥ 8 makes the projection of N onto the χ₇ part have minimum ≥ 1.
Together these bound det N₇ ≤ 3^{a₇}·γ_d^d·3^{a₇}. For t = 1 the line has norm ≤ 72.
Also not covered: whether a surviving T comes from an actual lattice L. Step B is a necessary condition only.
