# Audit of the rank-72 work (PLAN 8.23, 8.24) — 24 Dec 2026

Independent review. Tests: `scripts/audit_*.py` (each runs in one process, 1 s to 5 min). No existing file was changed.

## 1. Confirmed correct

**SL2(37) (sl2p_build / sl2p_classes / sl2p_family)**
- The group is SL2(37). `audit_sl2p_group.py`: S, T integral, unimodular, preserve B1 and B2, commute with omega,
  B2 = B1·omega, omega² = omega + 9; the group generated mod 3 (injective on finite subgroups of GL_n(Z)) has order
  50616, is perfect, centre of order 2, central quotient simple of order 25308. Same for p = 13 (order 2184).
- "All G-lattices are M·I" is true but is not checked or argued in the code. `audit_sl2p_modular.py`: M/lM has
  constituents 36+36 (not abs. irreducible, splitting degree 2) for l = 2, 19, 18a²+18b² for l = 3, 18⁴ for l = 37, so the
  18-dimensional constituent stays absolutely irreducible at every prime; with End unramified (next item) the local
  G-lattices correspond to ideals of End_G(M).
- Norm form: N(x) = Tr_{F/Q} nrd(x). The B1-adjoint is the canonical involution (x + x*, x x* in F checked), the
  determinant of the norm form is 37⁴/2⁸ = d_F⁴/2⁸, i.e. the order is maximal and the algebra unramified at all finite
  primes. Norm-1 units = vectors with N = 2 (only totally positive integer of trace 2 is 1). [O^× : O_F^×] = |O¹|/2
  because the fundamental unit has norm −1. zeta_F(−1) = 5/6 (formula checked against Q(√5): 1/30). Mass 5/12 correct.
- Two classes are all. `audit_sl2p_brandt.py` (all neighbours, no early stop): each class has exactly 8 neighbours of
  index 3^18 (4 per prime above 3); class 1 (24 units) → 8 in class 2; class 2 (6 units) → 6 in class 2, 2 in class 1.
  This satisfies B_12/e_1 = B_21/e_2 (8/12 = 2/3): an independent check of the unit counts. p = 13: 8 neighbours, 1 class.
- Fundamental domain and period: totally positive units are eps^(2k) (N eps = −1), a → a·eps² is an isometry (M is
  O_F-stable), t = a/a' has period eps⁴, the domain 1/eps² ≤ a/a' < eps² is one period; wrap-around point appended
  correctly; `gap()` is the exact maximum of min(P u², Q (r/u)²).
- **Lemma** (proved): V⊗R = ⊕_j V_j orthogonally (F acts by self-adjoint operators), q_t(x) = Σ t_j q_j(x), q_j ≥ 0.
  Hence min(L_{ts}) ≤ max(s)·min(L_t). The dual of (M, t) is (M#, 1/t), so min(L_{ts}*) ≤ min(L_t*)/min(s).
  Product ≤ (max s/min s)·product. For e = 2 with s = (σ, 1/σ) the factor is σ² = t_b/t_a, as coded.
  `audit_lemma_p13.py`: 0 violations on the 256 ordered pairs of the exact p = 13 table (with wrap-around); brute-force
  bound over 200000 real twists reproduces 63.92 and 62.55.
- Table entries reproduced (`audit_sl2p_members.py`): class 1, a = 43 − 12ω: det 1, even, explicit vector of norm 6
  (exact integer arithmetic). Class 2, same a: det 3^36, level 3, even, explicit vector of norm 10. p = 13: all 16 rows
  reproduced with exact minima; a = 8 − 3ω is even unimodular with min 4 (Leech); a = 6 + ω has det 3^12, min 6 and is
  isometric to √3·L* (`audit_p13_modular.py`, qfisom, verified exactly).

**Γ72 twists (gamma72_twist.py)**
- Gram(a) = G·a(Z) with a(Z) = a_0 + Σ a_k (Z^k + Z^−k) is the right form (Z in column convention, Z^T G Z = G; the code
  uses coefficient a_0 of 1, consistent with its embedding table; `Bk[0] = 2G` and `emb` are dead code).
- Tensor construction: Pr² = 7·Pr and (J⊗1)Pr = (1⊗J)Pr checked; det 1, even.
- "Two of the first three structures give minimum 6": **true**. `audit_gamma72_min6.py` prints explicit vectors of
  norm 6 (exact) for ideal lattices 0 and 1; ideal lattice 2 gives 8 on 14 copies and on 12 random copies.

**glattice.g / glat_family.py / glat_summary.py** (`audit_glat.py` on C3xL2_19_1, C3xL2_13_1, C3xL2_17_1, PGL2_19_1,
PGL2_17_1)
- Row/column conventions: generators integral, unimodular, isometries, Z central; transposition in Python is right.
- CM centre: Z not self-adjoint for 3 × L2(q); Z + Z* has the expected real minimal polynomial (degree 2, 3).
- Prep data: gram_0⁻¹ gram_k integral, charpoly = minpoly^(n/deg), eigenvalues of Σ c_k ω_k equal emb·c (so the total
  positivity test is right); stored unit logs are 2 log|σ_j(u)|; U^T Gram(a) U = Gram(a u²) with U unimodular.
- O_F-closure recomputed independently: same elementary divisors; index [O_F M : M] = 1 in all five cases.
- Dual: Gd = lev·G⁻¹/cd and product m1·m2·cd/lev are right, including the doubling of odd forms.
- Sublattice code: columns of C span Z^n + p^−k G Z^n, the dual of {x : Gx ≡ 0 mod p^k} = M ∩ p^k M*. Correct.
- Covering argument: grid on the parallelotope of unit-square logs, min over samples, cell factor
  exp(Σ 2 max|u_i|/K) ≥ exact cell factor. Valid and conservative. With the exact cell factor (max over cell vertices
  of max − min): PGL2(19) 55.3 instead of 68.2, PGL2(17) 44.7 instead of 60.4, 3 × L2(13) 11.2 instead of 11.5.
  Limiting the shifts to [−2, 2] only weakens the bound.
- All numbers in the table of 8.24 agree with results/glat_summary.json.

**PLAN 8.23, Hermitian tensor statement**: correct. Norm of a⊗b is Tr(h_A(a) h_B(b)) = h_A(a)·N_B(b) (N_B = Tr h_B);
L* = 𝔡⁻¹(A#⊗B#) = A⊗B* when A# = A; so min L·min L* ≤ h²·min(B) min(B*). Check: Barnes (h = 2) and Leech give 8.

## 2. Errors and weak points

1. **scripts/gamma72_twist.py:35–40** (the "14 isometric copies" safeguard) is not reliable.
   Failing case: `python3 scripts/audit_gamma72_min6.py 2 nolll` — same 14 copies (U_k = Z^k + Z^−k and dual bases),
   started from the HNF basis instead of the LLL basis: all 14 return 8 on both lattices of minimum 6.
   Random unimodular base changes do work: `audit_gamma72_hitrate.py 12` finds norm 6 on 12/12 random copies of
   structures 1 and 2 and 0/12 on structure 3. Replace the unit-twist copies by random base changes.
   Consequence for PLAN: "the norm-6 vectors appear only after passing to an isometric copy" is basis luck (in my run
   the LLL basis itself, copy k = 0, gives 6).
2. **scripts/gamma72_twist.py:62** deduplicates twists "up to Galois conjugation". L_a ≅ L_σ(a) needs an isometry
   inducing σ on Z[ζ13]. The normaliser of ⟨Z⟩ in Aut(Γ72) = (PSL2(7) × SL2(25)):2 induces only ⟨5⟩ = {1, 5, 8, 12} on
   ζ13, i.e. the subgroup of order 2 of Gal(Q(ζ13)⁺/Q). For the conjugates of order 3 there is no reason for an
   isometry (not disproved either). So the scan covers one of up to three lattices per key; "185 non-unit twists with
   coefficients in [−3, 3]" overstates the coverage.
3. **scripts/glat_family.py:100** uses `r["product"]` (maximum of the twist and of its sublattices) in the family
   bound. The lemma only applies to the twists. Stored result: results/glat_PGL2_19_1_family.json has
   family_bound 72.89 ≥ 72 ("not excluded"), while the correct value (glat_summary.py, base products) is 68.2. PLAN uses
   the right number; the json and the script printout are wrong.
4. **scripts/sl2p_build.py:20–22**: S⁴ = 1, (ST)³ = S², T^p = 1 do not present SL2(p) for p ≥ 7 (the quotient of
   SL2(Z) by the normal closure of T^p is infinite). The group is nevertheless SL2(37) (item 1 above); the script does
   not prove it.
5. **scripts/sl2_13c_family.py:56**: cell factor = spread of the far corner only. The supremum over the cell is the
   maximum over all vertices. Here the far corner is the maximum (4.86/K against 2.80/K), so 40.5 stands; the formula
   is wrong in general (glat_family.py line 104 overrides the same formula with a valid one).
6. Not an error, a gap: sl2p_classes.py never checks that every G-lattice is M·I; PLAN 8.23 states "finds all
   G-lattice classes". True by the MeatAxe check above; say so.

## 3. Rewording for PLAN 8.23 / 8.24

- 8.23 target paragraph: "above the Leech value 16" → "above γ_24² = 16 (Cohn–Kumar), which bounds min(B) min(B*) for
  every lattice of rank 24". State that A is Hermitian unimodular (A# = A) and h = min h(x, x) (Euclidean norm 2h).
- 8.23 item 1: "finds all G-lattice classes" → add "(the 18-dimensional constituent is absolutely irreducible modulo
  every prime, so G-lattices correspond to ideal classes of the maximal order End_G(M))".
- "Class 2: 3-modular member": only det 3^36, level 3, even is verified. Write "3-elementary (det 3^36)"; same for
  "N(a) = 27 gives a 3-modular lattice" in item 2. (For p = 13 the 3-modular claim is now verified by qfisom.)
- "best product found 45.8 / 48.7 / 48.3", and the columns "best product" of 8.24: these are products of BKZ-30
  upper bounds, not products of minima. Head the columns "largest upper bound found". The same for "min ≤" values.
  Exact: only the p = 13 table and min Γ72 = 8 (from the literature, not from this computation).
- "Units give Γ72 back (product 64)": the identification of structure 3 with Γ72 rests on BKZ finding nothing below 8
  (now 26 copies) plus the literature (exactly one structure gives 8). Say "consistent with Γ72".
- Side finding: replace "BKZ-50 on the LLL basis … returns 8; the norm-6 vectors appear only after passing to an
  isometric copy. The script now tests 14 isometric copies" by the facts of error 1.
- Item 2: "185 non-unit twists" → "185 representatives modulo Galois conjugation; conjugates of order 3 are not known
  to be isometric and were not scanned".
- 8.24 table: "centre degree" → "degree of the real subfield of the centre". Add that the family bounds are
  conservative (PGL2(19): 55.3 with the exact cell factor).
- 8.24 "Nothing is near": correct for the lattices tested; the PGL2(19) and PGL2(17) family bounds (68.2, 60.4) are
  loose because of 120 samples on a 3-dimensional torus, not because anything is near 72.
