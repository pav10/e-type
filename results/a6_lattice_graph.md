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
