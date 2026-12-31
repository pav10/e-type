# Route A, steps A3/A4: component screen for the extremal 5-modular lattice (64; det 5^32; min 18)

Generated from gap/a3_chars64.g, gap/a3_cexp.g, gap/a3_maxes.g and scripts/a4_screen.py (31 Dec 2026). Data: research/rank84-rank96/routeA/.

## Lemma (component bound)
- Let G ≤ Aut(L) and split V = V_S ⊕ V_T along rational constituents. Suppose z ∈ ℤG acts as c on V_S and as 0 on V_T, or more generally that locally at each prime p some element does so with p-part c_p.
- Then (L∩V_S)^# = π_S(L*), so c·(L∩V_S)^# ⊂ L*.
- Hence min(L_S)·min(L_S^#) ≥ (18·18/5)/c² = 64.8/c². The splitting is impossible when γ_r² < 64.8/c², where r = rank V_S.
- c_p = 1 when the mod-p reductions of V_S and V_T share no Brauer constituent: the glue at p is then 0.
- Otherwise c_p is the p-part of the least c that central elements can reach (class sums of G, or products of class sums of G and of a subgroup H). For cyclic H the bound is exact for ℤH.

## Results
- **Groups:** 837 library tables of order 10^5–10^13 whose primes are all in {2,3,5,7,11,17}.
- **Characters:** all faithful 64-dimensional rational characters with allowed prime-order types (results/aut_types64.md). That is 10575 characters; multiplicities are counted in steps of the Schur-index lower bound, which gives a superset.
- **Killed directly:** 5739.
- **Killed after restricting to subgroups:** 2138 more ({'cyclic': 1756, 'subgroup table': 382}). The subgroups used are stored subgroup tables (Maxes and fusion sources, depth 2) and every cyclic subgroup.
- **Survivors:** 2698. Of these, 2562 contain a 1-dimensional constituent, i.e. a rank ≤ 7 part on which a large normal subgroup acts trivially; 15 are isotypic.
- **Not covered:** 135 tables, all 2- and 3-local, where the enumeration of characters was truncated (node cap 3·10^6; a rerun at 4·10^7 was still truncated on most of them).

| order | table | survivors |
|---|---|---|
| 19906560 | (3x2^(1+6)_-.U4(2)).2 | 2 |
| 9953280 | 3x2^(1+6)_-.U4(2) | 2 |
| 6635520 | 2^(1+6)_-.U4(2).2 | 1 |
| 3317760 | 2^1+6.u4q2 | 1 |
| 3317760 | 2^6.U4(2).2 | 4 |
| 3317760 | 2^6:U4(2).2 | 4 |
| 1658880 | 2^6.U4(2) | 1 |
| 1658880 | P50/G1/L1/V1/ext2 | 1 |
| 1036800 | 2.(A6xA6).2^2 | 1797 |
| 622080 | 2.(A4xU4(2)) | 7 |
| 380160 | 2.M12.2 | 1 |
| 380160 | 2x2.M12 | 1 |
| 380160 | Isoclinic(2.M12.2) | 1 |
| 368640 | 2^(4+6):(A5x3):2 | 16 |
| 311040 | (3x2.U4(2)):2 | 35 |
| 288000 | (D10x2.(A5xA5).2).2 | 30 |
| 233280 | 3^4.A6.D8 | 92 |
| 207360 | 2x2.U4(2).2 | 1 |
| 190080 | 2.M12 | 1 |
| 184320 | 2^(4+6):(A5x3) | 8 |
| 155520 | (3xU4(2)):2 | 586 |
| 138240 | 2^6:3.s6 | 8 |
| 122880 | 2^(1+6)_-.2^4.A5 | 13 |
| 116640 | 3^4:(M10x2) | 70 |
| 103680 | 2.U4(2).2 | 15 |

## What survivors need
- **1-dimensional constituents:** glue exponents of the N-trivial part, via coinvariants H_0(N, π_T L). The bound must come from the module structure, not from central elements.
- **Isotypic and few-constituent cases:** for example the 64 of 2^{1+6}_-.U4(2).2, 2×32 of 2.M12 and of 2.(A6×A6).2², and 8×8 of 2.U4(2).2. These need multiplicity-lattice classification (A-T3) or explicit G-lattice enumeration (A5).
