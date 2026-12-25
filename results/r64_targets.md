# Rank 64, level 23: theta-series targets

Computed by `THETA_SCRATCH=… python3 scripts/theta_targets.py one 64 23 fast` (script unchanged; 1219 s, 887 exact LP calls); output copied verbatim to results/r64_theta_n64_p23.json.  This completes the map of results/theta_targets_map.md at (n, p) = (64, 23) ('not reached' there).

* Space: M_32(Γ₀(23)), χ⁰ (p = 23 ≡ 3 mod 4 forces k ≡ n/2 ≡ 0 mod 2): dimension 63 (= mfdim), spanned by monomials in 22 generators; T = 144 coefficients (Sturm bound 64); 40 surplus relations W-consistent.  The full space is reached.
* All 17 admissible k = 0, 2, …, 32 were run (k > 32: rescaled duals).  33–36 pairs (m, m') with m·m' ≥ 64·23 tested per k.
* **k = 0, …, 18: no target** (every pair excluded with an exact certificate: linear conditions or Farkas certificate of the LP).  This is a proof (prime level 23, even lattices, the stated genus conventions of theta_targets.py).
* k = 20, …, 32: **19 targets** (not excluded; existence not claimed).  'fast' mode: kissing-number ranges are not computed and the congruence-class exclusion of the LP range is not applied, so this list can only be longer than the full analysis would give.
* Cheapest: (23; 28; 32, 46), required γ = 8.1170 = 1.0146·√64 (free parameters 24).  Not cheaper than (5; 32; 18, 18) (1.0062) or (19; 30; 32, 38) (1.0061).  No unique theta series at level 23 (fewest free parameters: 16).

| k | m | m' | free | γ(L) | γ(L*) | required / √64 |
|---|---|---|---|---|---|---|
| 20 | 22 | 68 | 18 | 8.2581 | 7.8763 | 1.0323 |
| 20 | 22 | 70 | 17 | 8.2581 | 8.1079 | 1.0323 |
| 20 | 22 | 72 | 16 | 8.2581 | 8.3396 | 1.0424 |
| 22 | 24 | 62 | 20 | 8.1680 | 7.9206 | 1.0210 |
| 22 | 24 | 64 | 19 | 8.1680 | 8.1761 | 1.0220 |
| 24 | 26 | 58 | 21 | 8.0228 | 8.1724 | 1.0215 |
| 24 | 26 | 60 | 20 | 8.0228 | 8.4542 | 1.0568 |
| 26 | 28 | 54 | 22 | 7.8335 | 8.3920 | 1.0490 |
| 26 | 30 | 50 | 23 | 8.3930 | 7.7704 | 1.0491 |
| 26 | 30 | 52 | 22 | 8.3930 | 8.0812 | 1.0491 |
| 26 | 30 | 54 | 21 | 8.3930 | 8.3920 | 1.0491 |
| 28 | 32 | 46 | 24 | 8.1170 | 7.8847 | 1.0146 |
| 28 | 32 | 48 | 23 | 8.1170 | 8.2275 | 1.0284 |
| 30 | 34 | 44 | 24 | 7.8193 | 8.3183 | 1.0398 |
| 30 | 36 | 42 | 24 | 8.2793 | 7.9402 | 1.0349 |
| 30 | 36 | 44 | 23 | 8.2793 | 8.3183 | 1.0398 |
| 32 | 38 | 40 | 24 | 7.9235 | 8.3406 | 1.0426 |
| 32 | 40 | 38 | 24 | 8.3406 | 7.9235 | 1.0426 |
| 32 | 40 | 40 | 23 | 8.3406 | 8.3406 | 1.0426 |

Automorphism types of these targets: results/aut_types64.md (they are included there).
