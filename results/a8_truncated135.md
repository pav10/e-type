# Route A, A8: the 135 tables with truncated character enumeration (2 Jan 2027)

In A3/A4, 135 two- and three-local tables were not covered because the DFS in `gap/a3_chars64.g` truncated.

**Status: 122 of the 135 eliminated; 13 open.**

## New enumerator (`scripts/a8_fastenum.py`)

Same problem as A3: admissible faithful 64-dim characters Σ b_k·(lo_k ψ_k), with fixed dimensions of prime-order elements in the allowed sets of `results/aut_types64.md`.

The new ingredient is suffix feasibility per prime-order class. good[k, c, rem, fx] is True iff the partial state can be completed by orbits k, k+1, …, so every dead branch is cut at once. Classes with identical data are merged.

- **Speed.** Tables that truncated at 4·10^7 nodes now finish in 0.1–30 s.
- **Validation.**
  - Reproduces the A3 counts on all 28 complete tables tested; the only differences are on truncated tables, where A3 was partial.
  - The original GAP enumerator with no node cap gives the same 0, 0, 0, 3 on 3^(1+4):4S5, HN.2M13, 3^2+4:2(2^2xa4)2 and 3^4:2(S4xS4).2.

## Results (`routeA/a8/verdict135.json`, counts in `routeA/a8/enum_counts135.json`)

| reason | tables |
|---|---|
| no admissible faithful 64-dim character at all | 109 |
| contains a normal or stored subgroup already fully eliminated (restriction of an admissible character is admissible) | 7 |
| every character killed by the screen | 6 |
| **open** | **13** |

Tables in the "killed by the screen" row, with the argument:
- S3xU4(2).2, 3x(2^2xU4(2)):2, 2.2^(1+8)_+:(S3xS3xS3): A4 class-sum bound together with restriction to cyclic subgroups and to stored maximal subgroups.
- 2^(1+8)_+.(A4xA4).2, 3x2^(4+6).2^2.(3xS3), 3.(3^(1+4).[2^7.3]): the 5-adic lemma below.

## Two new criteria

**Generalised glue-rank bound** (`gap/a8_glue_rank_gen.g`, `scripts/a8_glue_rank_eval.py`).
- This is A7's bound |H_p| ≤ p^{k·min(t_p, d)}, now applied to every union S of constituents, not only to sets of linear ones.
- Both the Hermite form and the split criterion are checked.

**5-adic lemma** (`gap/a8_five_adic.g`, `scripts/a8_joint.py`).
- **Statement.** Let H ≤ Aut(L) with 5 ∤ |H|.
  - The central idempotents of QH are 5-integral, so L ⊗ Z_5 is the orthogonal sum of its isotypic parts L_i.
  - The discriminant group (Z/5)^32 is the sum of F_5H-submodules D_i ⊆ L_i^#/5L_i^#.
  - Hence 32 = Σ a_i, where each a_i is a sum of F_5-composition dimensions of V_i. These dimensions are χ(1)·|Frobenius-5 orbit|.
- **Consequence 1.** An absolutely irreducible 64-dim character is impossible, and so is any character whose F_5-composition dimensions cannot sum to 32.
- **Consequence 2 (joint split criterion).** For a union S with glue group H (no 5-part):
  - det(L∩V_S) = 5^{a}|H| and det(π_S L)^# = 5^{−a}|H|;
  - on the complement, the same with 32 − a in place of a;
  - all four lattices have minimum at least 18 (the two lattices) or 18/5 (the two duals).
  - Kill if no a ∈ A_S with 32 − a ∈ A_{S^c} satisfies the four Hermite inequalities.
- **Subgroups.** `gap/a8_sub_joint.g` applies the same test to 5′-subgroups (stored maxes, normal subgroups).

## The 13 open tables

| table | admissible characters | alive | remark |
|---|---|---|---|
| 2^(1+8)_+:(S3xS3xS3) | 250 | 224 | 4 × 16-dim over 2^(1+8); class-sum glue exponent 8 for every S; exponent ≤ 4 would kill via the 5-adic split |
| O8+(3)M27 | 322 | 296 | same shape |
| 2^2.(2^(1+8)_+:(S3xS3xS3)) | 38001 | screen pending | 5′-group |
| 2^(1+6).3^(1+2).2S4 | 136 | 8 | 16-dim pieces |
| 3^4:2(S4xS4).2 | 3 | 2 | 32 + 32; each piece F_5-irreducible |
| 2x3^4:(2xA6) | 620 | 230 | contains 3^4:(2xA6) (60 characters, all 60 + 4 linear: the 3^4:(M10×2) shape of A7) |
| (2^2xU4(2)):2 | 453 | 100 | 5 divides the order and there are no stored maxes |
| 2.(2^2xU4(2)).2 | 20258 | screen pending | 3x2.(2^2xU4(2)).2 reduces to it |
| 3x2.(2^2xU4(2)).2 | 43598 | — | reduces to 2.(2^2xU4(2)).2 |
| (3^(1+2):4x2.A6).2 | 36 | 14 | |
| (3^(1+2):8x2.A6).2 | 28 | 6 | |
| NDG(2.Co1,3^3) | 28 | 6 | |
| 3x2.(S6xS4) | 1203755 | unscreened | its subgroup 2.(S6xS4) has more than 2·10^6 characters |

**Next.** The open cases need A7-style explicit integral modules (exact annihilator exponents). The sharpest target is 2^(1+8)_+:(S3xS3xS3): if the exact glue exponent between its 16-dim pieces is ≤ 4, the 5-adic split kills it and O8+(3)M27 with it.
