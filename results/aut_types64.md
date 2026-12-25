# Types of automorphisms of prime order of the rank-64 prime-level targets

Generated entirely by `python3 scripts/r64_aut_types.py` (one process); do not edit by hand.  The tests are those of `scripts/aut_types.py` (imported unchanged), with Lemma D for odd f switched on as for ranks 80 and 92.  Method: G. Nebe, *Automorphisms of extremal unimodular lattices in dimension 72* (arXiv:1409.8473), §3, adapted to p-elementary lattices; lemmas and proofs in results/aut_types72.md (A, B, C, E, H, T) and results/aut_types92.md (0, D for odd f, T0 for families, P); nothing in them depends on n except the remark m m'/p ≥ n (here 64).  Lemma P is used only for m not a prime power; for m = 2^a (K/K⁺ ramified at 2) no parity condition is imposed.  **All exclusions are proofs**; surviving types are only not excluded. Estimates of numbers of lattices from masses are marked as such.

## Checks

* Lemmas on known lattices (asserted; Lemma D for odd f switched on):

  * Leech lattice (check): all 16 known types of elements of prime order survive every test.  gcd of the theta coefficients = 65520 = [2, 4; 3, 2; 5, 1; 7, 1; 13, 1]; its odd prime divisors are exactly the odd q with a fixed-point-free type passing A–E, H: [3, 5, 7, 13].
  * Γ72, extremal even unimodular of rank 72 (check): all 9 known types of elements of prime order survive every test.  gcd of the theta coefficients = 138181680 = [2, 4; 3, 3; 5, 1; 7, 1; 13, 1; 19, 1; 37, 1]; its odd prime divisors are exactly the odd q with a fixed-point-free type passing A–E, H: [3, 5, 7, 13, 19, 37].
  * Γ72 against Nebe, Theorem 3.4 (odd q): every type allowed there survives here.  Types surviving here that Nebe excludes by further arguments (enumeration of the genus of F, Lemma 2.3, bounds for modular lattices, ideal lattices for q = 71; none of these is implemented here): 3-(15,42)-15, 3-(16,40)-14, 3-(16,40)-16, 3-(17,38)-15, 3-(17,38)-17, 3-(24,24)-16, 3-(24,24)-18, 3-(24,24)-20, 3-(24,24)-22, 3-(25,22)-17, 3-(25,22)-19, 3-(25,22)-21, 3-(26,20)-16, 3-(26,20)-18, 3-(27,18)-15, 3-(27,18)-17, 3-(28,16)-16, 5-(15,12)-9, 5-(15,12)-11, 7-(9,18)-9, 7-(10,12)-8, 7-(10,12)-10, 7-(11,6)-5, 11-(6,12)-6, 17-(4,8)-4, 71-(1,2)-1.

* Masses (asserted): std_mass(ℤ[ζ₃], rank 2) × local factor at p against the enumerated genus of even quaternary lattices of determinant p² with pL* ⊆ L: p = 2 (inert): 1 class(es), mass 1/72; p = 5 (inert): 1 class(es), mass 1/18; p = 7 (split): 1 class(es), mass 0; p = 11 (inert): 3 class(es), mass 5/36.
  Also asserted: mass(ℤ[ζ₁₃], 2) = 1/312 + 1/676, mass(ℤ[ζ₇], 4) = 1/35280 + 1/57624, mass(ℤ[ζ₅], 2) = 1/600, mass(ℤ[ζ₃], 4) = 1/155520 (complete genera, as in the rank-72 script).  h⁻(m) = 2^(1−d)·|μ_K|·L_(K⁺)(0, χ)·(2 if m is not a prime power) from the exact L-values: h⁻(51) = 5, h⁻(55) = 10, h⁻(64) = 17, h⁻(68) = 8, h⁻(80) = 5, h⁻(96) = 9, h⁻(120) = 4 (compared with Washington's table of h⁻: 5, 10, 17, 8, 5, 9, 4; agreement: all).  Not compared with a table: h⁻(85) = 6205, h⁻(136) = 111744, h⁻(160) = 31365, h⁻(192) = 61353, h⁻(204) = 15440, h⁻(240) = 6400.

* Theta families: for all 75 targets the number of free parameters, the kissing numbers (unique series) and the congruence classes of the kissing numbers (families) recomputed here agree with the stored target lists (asserted); for the 1 unique series the family test T0 agrees with the gcd test for every odd q ≤ 61 (asserted).

* Hermite tests are floating-point comparisons of logarithms; smallest margin of a failed inequality: 4.6e-06; 87 distinct comparisons are equalities up to rounding (ranks 1, 2, 4, 6, 7, 8), treated as allowed.

## 1. The rank-64 targets

p = 2, 3, 7: no target (proved in results/theta_targets_map.md).  p = 5: 1, p = 11: 6, p = 13: 11, p = 17: 25, p = 19: 13, p = 23: 19 targets with k ≤ 32 (the rescaled duals (64 − k; m', m) have the same automorphism types, Lemma 0).  Level 23: results/r64_theta_n64_p23.json (results/r64_targets.md).  Required γ ≥ √64 = 8; best known γ in rank 64: 6.928 (results/theta_targets_map.md, 'Ne64 (table)').

Columns 'q = 5', 'q = 7': the n_q of the surviving types; 'q ≥ 11': all surviving types q-(n_q, n_1)-s; 'fpf': odd primes with a surviving fixed-point-free type (q − 1 | 64 forces q ∈ {3, 5, 17}).  q = 2, 3 survive with fixed points for every target.

| p | k | m | m' | free | γ(L) | γ(L*) | q = 5: n_q | q = 7: n_q | q ≥ 11: surviving types | fpf |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 32 | 18 | 18 | 0 | 8.0498 | 8.0498 | 11–14,16 | 10 | 11-(6,4)-4; 17-(4,0)-0 | 3, 5, 17 |
| 11 | 24 | 20 | 36 | 4 | 8.1378 | 8.0433 | 12–13,16 | – | 11-(6,4)-4 | 3, 5 |
| 11 | 28 | 22 | 32 | 5 | 7.7057 | 8.3055 | 11–14,16 | 9 | 11-(6,4)-4 | 3, 5 |
| 11 | 30 | 24 | 30 | 5 | 7.7994 | 8.3923 | 12–14,16 | 9 | 11-(6,4)-4 | 5 |
| 11 | 32 | 26 | 28 | 5 | 7.8393 | 8.4423 | 11–14,16 | 10 | 11-(6,4)-4; 17-(4,0)-0 | 3, 5, 17 |
| 11 | 32 | 28 | 26 | 5 | 8.4423 | 7.8393 | 11–14,16 | 10 | 11-(6,4)-4; 17-(4,0)-0 | 3, 5, 17 |
| 11 | 32 | 28 | 28 | 4 | 8.4423 | 8.4423 | 11–14,16 | 10 | 11-(6,4)-4; 17-(4,0)-0 | 3, 5, 17 |
| 13 | 25 | 22 | 38 | 6 | 8.0777 | 7.9611 | 12–13 | 9 | 13-(5,4)-4 | – |
| 13 | 31 | 28 | 30 | 7 | 8.0834 | 7.9936 | 12–13 | 9 | 11-(6,4)-4; 13-(5,4)-4 | – |
| 13 | 23 | 20 | 42 | 5 | 7.9562 | 8.1214 | 11–14 | 9 | 13-(5,4)-4 | – |
| 13 | 29 | 26 | 32 | 7 | 8.1324 | 7.8698 | 11,13 | 9 | 13-(5,4)-4 | – |
| 13 | 27 | 24 | 36 | 6 | 8.1333 | 8.1715 | 12,14 | 9 | 13-(5,4)-4 | – |
| 13 | 30 | 26 | 32 | 8 | 7.8129 | 8.1916 | 12–13 | 9–10 | 13-(5,4)-3,4 | 3 |
| 13 | 26 | 22 | 38 | 7 | 7.7604 | 8.2867 | 12–13 | 9 | 13-(5,4)-4 | 3 |
| 13 | 32 | 28 | 30 | 8 | 7.7658 | 8.3205 | 12,14,16 | 9–10 | 11-(6,4)-4; 13-(5,4)-3,4; 17-(4,0)-0 | 3, 5, 17 |
| 13 | 32 | 30 | 28 | 8 | 8.3205 | 7.7658 | 12,14,16 | 9–10 | 11-(6,4)-4; 13-(5,4)-3,4; 17-(4,0)-0 | 3, 5, 17 |
| 13 | 32 | 30 | 30 | 7 | 8.3205 | 8.3205 | 12,14,16 | 9–10 | 11-(6,4)-4; 13-(5,4)-3,4; 17-(4,0)-0 | 3, 5, 17 |
| 13 | 29 | 26 | 34 | 6 | 8.1324 | 8.3616 | 11,13 | 9 | 13-(5,4)-4 | – |
| 17 | 31 | 32 | 34 | 15 | 8.1124 | 7.8891 | 12–13 | – | – | – |
| 17 | 18 | 18 | 62 | 8 | 8.1135 | 8.0911 | 14 | – | 17-(4,0)-0 | 17 |
| 17 | 28 | 28 | 40 | 14 | 8.1066 | 8.1270 | 12–14 | 9 | 17-(4,0)-0 | 3, 17 |
| 17 | 23 | 22 | 50 | 12 | 7.9475 | 8.1417 | 11,13–14 | 9 | – | – |
| 17 | 27 | 26 | 42 | 14 | 7.8682 | 8.1639 | 12,14 | 9 | – | – |
| 17 | 25 | 24 | 46 | 13 | 7.9354 | 8.1838 | 12–13 | – | – | – |
| 17 | 26 | 26 | 42 | 14 | 8.2244 | 7.8103 | 12–13 | – | 17-(4,0)-0 | 17 |
| 17 | 26 | 26 | 44 | 13 | 8.2244 | 8.1823 | 12–13 | – | 17-(4,0)-0 | 17 |
| 17 | 32 | 32 | 34 | 15 | 7.7611 | 8.2462 | 12,14,16 | 10 | 11-(6,4)-4; 13-(5,4)-3; 17-(4,0)-0 | 3, 5, 17 |
| 17 | 32 | 34 | 32 | 15 | 8.2462 | 7.7611 | 12,14,16 | 10 | 11-(6,4)-4; 13-(5,4)-3; 17-(4,0)-0 | 3, 5, 17 |
| 17 | 32 | 34 | 34 | 14 | 8.2462 | 8.2462 | 12,14,16 | 10 | 11-(6,4)-4; 13-(5,4)-3; 17-(4,0)-0 | 3, 5, 17 |
| 17 | 20 | 20 | 56 | 10 | 8.2512 | 7.9846 | 12–13 | 9 | 17-(4,0)-0 | 3, 17 |
| 17 | 20 | 20 | 58 | 9 | 8.2512 | 8.2698 | 12–13 | 9 | 17-(4,0)-0 | 3, 17 |
| 17 | 24 | 24 | 46 | 13 | 8.2946 | 7.8294 | 11,13,16 | – | 17-(4,0)-0 | 3, 5, 17 |
| 17 | 24 | 24 | 48 | 12 | 8.2946 | 8.1698 | 13,16 | – | 17-(4,0)-0 | 3, 5, 17 |
| 17 | 22 | 22 | 50 | 12 | 8.3072 | 7.7891 | 12 | 9 | 11-(6,4)-4; 17-(4,0)-0 | 17 |
| 17 | 22 | 22 | 52 | 11 | 8.3072 | 8.1007 | 12 | 9 | 11-(6,4)-4; 17-(4,0)-0 | 17 |
| 17 | 29 | 30 | 38 | 14 | 8.3095 | 8.0702 | 11,13 | 9 | – | – |
| 17 | 31 | 32 | 36 | 14 | 8.1124 | 8.3532 | 12 | – | – | – |
| 17 | 30 | 30 | 38 | 14 | 7.9497 | 8.4354 | 13 | 9 | 17-(4,0)-0 | 17 |
| 17 | 30 | 32 | 34 | 15 | 8.4796 | 7.5475 | 11,13 | 9 | 17-(4,0)-0 | 17 |
| 17 | 30 | 32 | 36 | 14 | 8.4796 | 7.9915 | 13 | 9 | 17-(4,0)-0 | 17 |
| 17 | 30 | 32 | 38 | 13 | 8.4796 | 8.4354 | 13 | 9 | 17-(4,0)-0 | 17 |
| 17 | 29 | 28 | 40 | 14 | 7.7555 | 8.4949 | 11,13 | 9 | – | – |
| 17 | 29 | 30 | 40 | 13 | 8.3095 | 8.4949 | 11,13 | 9 | – | – |
| 19 | 30 | 32 | 38 | 17 | 8.0489 | 7.9514 | 12–14 | 9 | – | 3 |
| 19 | 22 | 22 | 56 | 13 | 7.9956 | 8.1097 | 12–13 | 9 | 11-(6,4)-4 | 3 |
| 19 | 20 | 20 | 62 | 11 | 7.9693 | 8.1893 | 11–14,16 | 9 | – | 3, 5 |
| 19 | 18 | 18 | 68 | 9 | 7.8636 | 8.1923 | 12–14 | – | – | 3 |
| 19 | 24 | 24 | 52 | 14 | 7.9557 | 8.2562 | 12–13,16 | – | – | 3, 5 |
| 19 | 32 | 36 | 34 | 17 | 8.2590 | 7.8001 | 11–14,16 | 10 | 11-(6,4)-4; 17-(4,0)-0 | 3, 5, 17 |
| 19 | 32 | 34 | 36 | 17 | 7.8001 | 8.2590 | 11–14,16 | 10 | 11-(6,4)-4; 17-(4,0)-0 | 3, 5, 17 |
| 19 | 32 | 36 | 36 | 16 | 8.2590 | 8.2590 | 11–14,16 | 10 | 11-(6,4)-4; 17-(4,0)-0 | 3, 5, 17 |
| 19 | 28 | 30 | 42 | 16 | 8.2731 | 8.0159 | 12–14,16 | 9 | – | 3, 5 |
| 19 | 26 | 26 | 48 | 15 | 7.8610 | 8.3557 | 11–13 | – | – | 3 |
| 19 | 30 | 32 | 40 | 16 | 8.0489 | 8.3699 | 12–14 | 9 | – | 3 |
| 19 | 28 | 28 | 44 | 16 | 7.7215 | 8.3976 | 12–13,16 | 9 | – | 3, 5 |
| 19 | 28 | 30 | 44 | 15 | 8.2731 | 8.3976 | 12–13,16 | 9 | – | 3, 5 |
| 23 | 28 | 32 | 46 | 24 | 8.1170 | 7.8847 | 12,14 | 9 | 11-(6,4)-4 | 3 |
| 23 | 22 | 24 | 62 | 20 | 8.1680 | 7.9206 | 12 | 9 | 11-(6,4)-4 | – |
| 23 | 24 | 26 | 58 | 21 | 8.0228 | 8.1724 | 13,16 | – | 11-(6,4)-4 | 3, 5 |
| 23 | 22 | 24 | 64 | 19 | 8.1680 | 8.1761 | 12 | 9 | 11-(6,4)-4 | – |
| 23 | 28 | 32 | 48 | 23 | 8.1170 | 8.2275 | 12 | 9 | 11-(6,4)-4 | 3 |
| 23 | 20 | 22 | 68 | 18 | 8.2581 | 7.8763 | 12–13 | 9 | 11-(6,4)-4 | 3 |
| 23 | 20 | 22 | 70 | 17 | 8.2581 | 8.1079 | 12–13 | 9 | 11-(6,4)-4 | 3 |
| 23 | 30 | 36 | 42 | 24 | 8.2793 | 7.9402 | 13 | 9 | 11-(6,4)-4 | – |
| 23 | 30 | 34 | 44 | 24 | 7.8193 | 8.3183 | 13 | 9 | 11-(6,4)-4 | – |
| 23 | 30 | 36 | 44 | 23 | 8.2793 | 8.3183 | 13 | 9 | 11-(6,4)-4 | – |
| 23 | 20 | 22 | 72 | 16 | 8.2581 | 8.3396 | 12–13 | 9 | 11-(6,4)-4 | 3 |
| 23 | 32 | 38 | 40 | 24 | 7.9235 | 8.3406 | 12,14,16 | 10 | 11-(6,4)-4; 13-(5,4)-3; 17-(4,0)-0 | 3, 5, 17 |
| 23 | 32 | 40 | 38 | 24 | 8.3406 | 7.9235 | 12,14,16 | 10 | 11-(6,4)-4; 13-(5,4)-3; 17-(4,0)-0 | 3, 5, 17 |
| 23 | 32 | 40 | 40 | 23 | 8.3406 | 8.3406 | 12,14,16 | 10 | 11-(6,4)-4; 13-(5,4)-3; 17-(4,0)-0 | 3, 5, 17 |
| 23 | 26 | 28 | 54 | 22 | 7.8335 | 8.3920 | 12 | – | 11-(6,4)-4 | – |
| 23 | 26 | 30 | 50 | 23 | 8.3930 | 7.7704 | 12–13 | – | 11-(6,4)-4 | – |
| 23 | 26 | 30 | 52 | 22 | 8.3930 | 8.0812 | 12–13 | – | 11-(6,4)-4 | – |
| 23 | 26 | 30 | 54 | 21 | 8.3930 | 8.3920 | 12 | – | 11-(6,4)-4 | – |
| 23 | 24 | 26 | 60 | 20 | 8.0228 | 8.4542 | 13,16 | – | 11-(6,4)-4 | 3, 5 |

## 2. Targets with a unique theta series

| target | a_(m/2), a_(m/2+1) | b_(m'/2), b_(m'/2+1) | gcd of all a_j, b_j (j ≥ 1) |
|---|---|---|---|
| (5; 32; 18, 18) | 21281280000, 117273692160 | 21281280000, 117273692160 | 16320 = [2, 6; 3, 1; 5, 1; 17, 1] |

## 3. Full tables for a shortlist

All targets with a unique theta series and the cheapest target of each level.  For q = 2, 3 only the surviving n_q are listed.

### (p; k; m, m') = (5; 32; 18, 18)

n = 64, p = 5, k = 32, min L ≥ 18, min L* ≥ 18/5; unique theta series (tests T0, T1).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {26–38} (41 types (n_q, s); s, k_F not listed); and 2-(64,0)-0 | 1–4: Hermite [Z]<br>5–6,8–15,17: Hermite [F, L*∩QF, Z]<br>7,16,18–25: Hermite [F, L*∩QF, L*∩QZ, Z]<br>39–57: Hermite [F, L*∩QF]<br>58–63: Hermite [F] |
| 3 | 2 | n_q ∈ {16–24} (17 types (n_q, s); s, k_F not listed); and 3-(32,0)-0 | 1–2: Hermite [Z]<br>3–14: Hermite [F, L*∩QF, Z]<br>15: Hermite [F, L*∩QF, L*∩QZ, Z]<br>25–29: Hermite [F, L*∩QF]<br>30–31: Hermite [F] |
| 5 | – | 5-(11,20)-11 [10]<br>5-(12,16)-10 [8]; 5-(12,16)-11 [7,9]; 5-(12,16)-12 [6,8,10]<br>5-(13,12)-9 [6]; 5-(13,12)-10 [5,7]; 5-(13,12)-11 [4,6,8]; 5-(13,12)-12 [3,5,7,9]<br>5-(14,8)-8 [4]<br>5-(16,0)-0 [0] | 1: Hermite [Z]<br>2–4: Hermite [F, L*∩QF, Z]<br>5–10,15: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(10,4)-4 [2] | 1,3–9: Hermite [F, L*∩QF]<br>2: Hermite [F, L*∩QF, Z] |
| 11 | 5 | 11-(6,4)-4 [2] | 1–5: Hermite [F, L*∩QF] |
| 13 | 4 | **none** | 1–5: Hermite [F, L*∩QF] |
| 17 | 16 | 17-(4,0)-0 [0] | 1–3: Hermite [F, L*∩QF] |
| 19 | 9 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F]<br>3: structure (B,C) |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 29 | 14 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 3 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 37 | 36 | **none** | 1: structure (B,C) |
| 41 | 20 | **none** | 1: Hermite [F] |
| 43 | 42 | **none** | 1: structure (B,C) |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |

### (p; k; m, m') = (11; 24; 20, 36)

n = 64, p = 11, k = 24, min L ≥ 20, min L* ≥ 36/11; 4 free parameters (test T0 on the integral family; T1 not applied).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {26–38} (35 types (n_q, s); s, k_F not listed); and 2-(64,0)-0 | 1–3: Hermite [L*∩QZ, Z]<br>4: Hermite [F, L*∩QZ, Z]<br>5,19–25: Hermite [F, L*∩QF, L*∩QZ, Z]<br>6–18: Hermite [F, L*∩QF, Z]<br>39–63: Hermite [F, L*∩QF] |
| 3 | 2 | n_q ∈ {16–24} (14 types (n_q, s); s, k_F not listed); and 3-(32,0)-0 | 1: Hermite [L*∩QZ, Z]<br>2: Hermite [F, Z]<br>3–14: Hermite [F, L*∩QF, Z]<br>15,25–31: Hermite [F, L*∩QF] |
| 5 | 1 | 5-(12,16)-10 [6]; 5-(12,16)-12 [6]<br>5-(13,12)-11 [4,6]<br>5-(16,0)-0 [0] | 1: Hermite [F, Z]<br>2–4: Hermite [F, L*∩QF, Z]<br>5–11,14–15: Hermite [F, L*∩QF] |
| 7 | 3 | **none** | 1–9: Hermite [F, L*∩QF]<br>10: Hermite [F] |
| 11 | – | 11-(6,4)-4 [2] | 1–5: Hermite [F, L*∩QF] |
| 13 | 12 | **none** | 1–4: Hermite [F, L*∩QF]<br>5: Hermite [F] |
| 17 | 16 | **none** | 1–2: Hermite [F, L*∩QF]<br>3: Hermite [F]<br>4: structure (C) |
| 19 | 3 | **none** | 1–3: Hermite [F, L*∩QF] |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 29 | 28 | **none** | 1: Hermite [L*∩QF]<br>2: structure (B,C) |
| 31 | 30 | **none** | 1: Hermite [L*∩QF]<br>2: structure (B,C) |
| 37 | 6 | **none** | 1: Hermite [F, L*∩QF] |
| 41 | 40 | **none** | 1: Hermite [L*∩QF] |
| 43 | 7 | **none** | 1: Hermite [F] |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 26 | **none** | 1: structure (B,C) |
| 59 | 58 | **none** | 1: structure (B,C) |
| 61 | 4 | **none** | 1: Hermite [F, L*∩QF] |

### (p; k; m, m') = (13; 25; 22, 38)

n = 64, p = 13, k = 25, min L ≥ 22, min L* ≥ 38/13; 6 free parameters (test T0 on the integral family; T1 not applied).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {25–39} (38 types (n_q, s); s, k_F not listed); and 2-(64,0)-0 | 1–3: Hermite [L*∩QZ, Z]<br>4: Hermite [F, L*∩QZ, Z]<br>5,7,18–24: Hermite [F, L*∩QF, L*∩QZ, Z]<br>6,8–17: Hermite [F, L*∩QF, Z]<br>40–63: Hermite [F, L*∩QF] |
| 3 | 1 | n_q ∈ {15–24} (17 types (n_q, s); s, k_F not listed) | 1: Hermite [L*∩QZ, Z]<br>2: Hermite [F, Z]<br>3–13: Hermite [F, L*∩QF, Z]<br>14,25–30: Hermite [F, L*∩QF]<br>31: Hermite [F]<br>32: structure (C) |
| 5 | 4 | 5-(12,16)-12 [5]<br>5-(13,12)-11 [5] | 1: Hermite [F, Z]<br>2–3: Hermite [F, L*∩QF, Z]<br>4–11,14: Hermite [F, L*∩QF]<br>15: Hermite [F]<br>16: structure (C) |
| 7 | 2 | 7-(9,10)-9 [3,5] | 1: Hermite [F, L*∩QF, Z]<br>2–8,10: Hermite [F, L*∩QF] |
| 11 | 10 | **none** | 1–4: Hermite [F, L*∩QF]<br>5: Hermite [F]<br>6: structure (B,C) |
| 13 | – | 13-(5,4)-4 [2] | 1–4: Hermite [F, L*∩QF] |
| 17 | 4 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: structure (C) |
| 19 | 18 | **none** | 1–3: Hermite [F, L*∩QF] |
| 23 | 11 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 29 | 14 | **none** | 1: Hermite [F, L*∩QF]<br>2: structure (B,C) |
| 31 | 30 | **none** | 1: Hermite [L*∩QF]<br>2: structure (B,C) |
| 37 | 36 | **none** | 1: Hermite [L*∩QF] |
| 41 | 40 | **none** | 1: structure (B,C) |
| 43 | 21 | **none** | 1: structure (B,C) |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 13 | **none** | 1: structure (B,C) |
| 59 | 58 | **none** | 1: structure (B,C) |
| 61 | 3 | **none** | 1: Hermite [F] |

### (p; k; m, m') = (17; 31; 32, 34)

n = 64, p = 17, k = 31, min L ≥ 32, min L* ≥ 2; 15 free parameters (test T0 on the integral family; T1 not applied).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {25–39} (36 types (n_q, s); s, k_F not listed); and 2-(64,0)-0 | 1–3: Hermite [L*∩QZ, Z]<br>4,20–24: Hermite [F, L*∩QF, L*∩QZ, Z]<br>5–19: Hermite [F, L*∩QF, Z]<br>40–63: Hermite [F, L*∩QF] |
| 3 | 2 | n_q ∈ {16–23} (13 types (n_q, s); s, k_F not listed) | 1: Hermite [L*∩QZ, Z]<br>2: Hermite [F, Z]<br>3–13,15: Hermite [F, L*∩QF, Z]<br>14,24–30: Hermite [F, L*∩QF]<br>31: Hermite [F]<br>32: structure (C) |
| 5 | 4 | 5-(12,16)-12 [7]<br>5-(13,12)-11 [7] | 1: Hermite [F, Z]<br>2: Hermite [F, L*∩QF, Z]<br>3–11,14–15: Hermite [F, L*∩QF]<br>16: structure (C) |
| 7 | 6 | **none** | 1,3–9: Hermite [F, L*∩QF]<br>2: Hermite [F, L*∩QF, Z]<br>10: Hermite [F] |
| 11 | 10 | **none** | 1–5: Hermite [F, L*∩QF]<br>6: Hermite [F] |
| 13 | 6 | **none** | 1–4: Hermite [F, L*∩QF]<br>5: Hermite [F] |
| 17 | – | **none** | 1–3: Hermite [F, L*∩QF]<br>4: structure (B) |
| 19 | 9 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F]<br>3: structure (B,C) |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 29 | 4 | **none** | 1–2: Hermite [F, L*∩QF] |
| 31 | 30 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 37 | 36 | **none** | 1: structure (B,C) |
| 41 | 40 | **none** | 1: structure (B,C) |
| 43 | 21 | **none** | 1: structure (B,C) |
| 47 | 23 | **none** | 1: structure (B,C) |
| 53 | 26 | **none** | 1: Hermite [F] |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 60 | **none** | 1: structure (B,C) |

### (p; k; m, m') = (19; 30; 32, 38)

n = 64, p = 19, k = 30, min L ≥ 32, min L* ≥ 2; 17 free parameters (test T0 on the integral family; T1 not applied).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {25–39} (39 types (n_q, s); s, k_F not listed); and 2-(64,0)-0 | 1–3: Hermite [L*∩QZ, Z]<br>4,18–24: Hermite [F, L*∩QF, L*∩QZ, Z]<br>5–17: Hermite [F, L*∩QF, Z]<br>40–63: Hermite [F, L*∩QF] |
| 3 | 1 | n_q ∈ {15,17–24} (15 types (n_q, s); s, k_F not listed); and 3-(32,0)-0 | 1: Hermite [L*∩QZ, Z]<br>2: Hermite [F, Z]<br>3–13: Hermite [F, L*∩QF, Z]<br>14,16,25–31: Hermite [F, L*∩QF] |
| 5 | 2 | 5-(12,16)-12 [8]<br>5-(13,12)-11 [6]<br>5-(14,8)-8 [4] | 1: Hermite [F, Z]<br>2–3: Hermite [F, L*∩QF, Z]<br>4–11,15: Hermite [F, L*∩QF]<br>16: structure (D) |
| 7 | 6 | 7-(9,10)-9 [6] | 1–8: Hermite [F, L*∩QF]<br>10: Hermite [F] |
| 11 | 10 | **none** | 1–5: Hermite [F, L*∩QF]<br>6: Hermite [F] |
| 13 | 12 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: Hermite [F]<br>5: structure (B,C) |
| 17 | 8 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: structure (C) |
| 19 | – | **none** | 1–3: Hermite [F, L*∩QF] |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 29 | 28 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 15 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 37 | 36 | **none** | 1: structure (B,C) |
| 41 | 40 | **none** | 1: structure (B,C) |
| 43 | 42 | **none** | 1: structure (B,C) |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |

### (p; k; m, m') = (23; 28; 32, 46)

n = 64, p = 23, k = 28, min L ≥ 32, min L* ≥ 2; 24 free parameters (test T0 on the integral family; T1 not applied).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {25–39} (39 types (n_q, s); s, k_F not listed); and 2-(64,0)-0 | 1–2: Hermite [L*∩QZ, Z]<br>3: Hermite [F, L*∩QZ, Z]<br>4,6–16,18–19: Hermite [F, L*∩QF, Z]<br>5,17,20–24: Hermite [F, L*∩QF, L*∩QZ, Z]<br>40–63: Hermite [F, L*∩QF] |
| 3 | 2 | n_q ∈ {16–23} (15 types (n_q, s); s, k_F not listed); and 3-(32,0)-0 | 1: Hermite [L*∩QZ, Z]<br>2: Hermite [F, Z]<br>3–14: Hermite [F, L*∩QF, Z]<br>15,24–31: Hermite [F, L*∩QF] |
| 5 | 4 | 5-(12,16)-12 [8]<br>5-(14,8)-8 [4] | 1: Hermite [F, Z]<br>2: Hermite [F, L*∩QF, Z]<br>3–11,13,15: Hermite [F, L*∩QF]<br>16: structure (D) |
| 7 | 3 | 7-(9,10)-9 [4] | 1–8: Hermite [F, L*∩QF]<br>10: Hermite [L*∩QF] |
| 11 | 1 | 11-(6,4)-4 [2] | 1: Hermite [F, L*∩QF, Z]<br>2–5: Hermite [F, L*∩QF] |
| 13 | 6 | **none** | 1–4: Hermite [F, L*∩QF]<br>5: Hermite [L*∩QF] |
| 17 | 16 | **none** | 1–2: Hermite [F, L*∩QF]<br>3: Hermite [L*∩QF]<br>4: structure (C) |
| 19 | 9 | **none** | 1–2: Hermite [F, L*∩QF]<br>3: Hermite [L*∩QF] |
| 23 | – | **none** | 1–2: Hermite [F, L*∩QF] |
| 29 | 7 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 10 | **none** | 1: Hermite [F, L*∩QF]<br>2: structure (B,C) |
| 37 | 12 | **none** | 1: Hermite [F, L*∩QF] |
| 41 | 10 | **none** | 1: Hermite [F, L*∩QF] |
| 43 | 21 | **none** | 1: structure (B,C) |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 4 | **none** | 1: Hermite [F, L*∩QF] |
| 59 | 58 | **none** | 1: structure (B,C) |
| 61 | 20 | **none** | 1: structure (B,C) |

## 4. Primes q ≥ 7

For each prime q ≥ 7 and each n_q: the targets admitting the type and the tests excluding it for the others (first failing test group).

| q | n_q | n_1 | targets admitting (s) | (p, k)×count | excluded by (number of targets) |
|---|---|---|---|---|---|
| 7 | 1 | 58 | **0** | – | Hermite: 75 |
| 7 | 2 | 52 | **0** | – | Hermite: 75 |
| 7 | 3 | 46 | **0** | – | Hermite: 75 |
| 7 | 4 | 40 | **0** | – | Hermite: 75 |
| 7 | 5 | 34 | **0** | – | Hermite: 75 |
| 7 | 6 | 28 | **0** | – | Hermite: 75 |
| 7 | 7 | 22 | **0** | – | Hermite: 75 |
| 7 | 8 | 16 | **0** | – | Hermite: 75 |
| 7 | 9 | 10 | 44 (s ∈ {7,9}) | (11, 28)×1, (11, 30)×1, (13, 23)×1, (13, 25)×1, (13, 26)×1, (13, 27)×1, (13, 29)×2, (13, 30)×1, (13, 31)×1, (13, 32)×3, (17, 20)×2, (17, 22)×2, (17, 23)×1, (17, 27)×1, (17, 28)×1, (17, 29)×3, (17, 30)×4, (19, 20)×1, (19, 22)×1, (19, 28)×3, (19, 30)×2, (23, 20)×3, (23, 22)×2, (23, 28)×2, (23, 30)×3 | Hermite: 31 |
| 7 | 10 | 4 | 17 (s ∈ {4}) | (5, 32)×1, (11, 32)×3, (13, 30)×1, (13, 32)×3, (17, 32)×3, (19, 32)×3, (23, 32)×3 | Hermite: 54, structure (B,C): 4 |
| 11 | 1 | 54 | **0** | – | Hermite: 75 |
| 11 | 2 | 44 | **0** | – | Hermite: 75 |
| 11 | 3 | 34 | **0** | – | Hermite: 75 |
| 11 | 4 | 24 | **0** | – | Hermite: 75 |
| 11 | 5 | 14 | **0** | – | Hermite: 75 |
| 11 | 6 | 4 | 39 (s ∈ {4}) | (5, 32)×1, (11, 24)×1, (11, 28)×1, (11, 30)×1, (11, 32)×3, (13, 31)×1, (13, 32)×3, (17, 22)×2, (17, 32)×3, (19, 22)×1, (19, 32)×3, (23, 20)×3, (23, 22)×2, (23, 24)×2, (23, 26)×4, (23, 28)×2, (23, 30)×3, (23, 32)×3 | Hermite: 17, structure (B,C): 19 |
| 13 | 1 | 52 | **0** | – | Hermite: 75 |
| 13 | 2 | 40 | **0** | – | Hermite: 75 |
| 13 | 3 | 28 | **0** | – | Hermite: 75 |
| 13 | 4 | 16 | **0** | – | Hermite: 75 |
| 13 | 5 | 4 | 17 (s ∈ {3,4}) | (13, 23)×1, (13, 25)×1, (13, 26)×1, (13, 27)×1, (13, 29)×2, (13, 30)×1, (13, 31)×1, (13, 32)×3, (17, 32)×3, (23, 32)×3 | Hermite: 42, structure (B,C): 16 |
| 17 | 1 | 48 | **0** | – | Hermite: 75 |
| 17 | 2 | 32 | **0** | – | Hermite: 75 |
| 17 | 3 | 16 | **0** | – | Hermite: 75 |
| 17 | 4 | 0 | 30 (s ∈ {0}) | (5, 32)×1, (11, 32)×3, (13, 32)×3, (17, 18)×1, (17, 20)×2, (17, 22)×2, (17, 24)×2, (17, 26)×2, (17, 28)×1, (17, 30)×4, (17, 32)×3, (19, 32)×3, (23, 32)×3 | structure (B): 8, structure (C): 36, structure (D): 1 |
| 19 | 1 | 46 | **0** | – | Hermite: 75 |
| 19 | 2 | 28 | **0** | – | Hermite: 75 |
| 19 | 3 | 10 | **0** | – | Hermite: 49, structure (B,C): 26 |
| 23 | 1 | 42 | **0** | – | Hermite: 75 |
| 23 | 2 | 20 | **0** | – | Hermite: 75 |
| 29 | 1 | 36 | **0** | – | Hermite: 75 |
| 29 | 2 | 8 | **0** | – | Hermite: 59, structure (B,C): 16 |
| 31 | 1 | 34 | **0** | – | Hermite: 75 |
| 31 | 2 | 4 | **0** | – | Hermite: 37, structure (B,C): 38 |
| 37 | 1 | 28 | **0** | – | Hermite: 50, structure (B,C): 25 |
| 41 | 1 | 24 | **0** | – | Hermite: 34, structure (B,C): 41 |
| 43 | 1 | 22 | **0** | – | Hermite: 19, structure (B,C): 56 |
| 47 | 1 | 18 | **0** | – | Hermite: 2, structure (B,C): 73 |
| 53 | 1 | 12 | **0** | – | Hermite: 49, structure (B,C): 26 |
| 59 | 1 | 6 | **0** | – | structure (B,C): 75 |
| 61 | 1 | 4 | **0** | – | Hermite: 27, structure (B,C): 48 |

**Primes q ≥ 11 surviving for some target:** 11, 13, 17.

**q = 11 (φ = 10).**  11-(1,54): none (Hermite: 75); 11-(2,44): none (Hermite: 75); 11-(3,34): none (Hermite: 75); 11-(4,24): none (Hermite: 75); 11-(5,14): none (Hermite: 75); 11-(6,4): 39 targets: (5; 32; 18, 18) s∈{4}, (11; 24; 20, 36) s∈{4}, (11; 28; 22, 32) s∈{4}, (11; 30; 24, 30) s∈{4}, (11; 32; 26, 28) s∈{4}, (11; 32; 28, 26) s∈{4}, (11; 32; 28, 28) s∈{4}, (13; 31; 28, 30) s∈{4}, (13; 32; 28, 30) s∈{4}, (13; 32; 30, 28) s∈{4}, (13; 32; 30, 30) s∈{4}, (17; 22; 22, 50) s∈{4}, (17; 22; 22, 52) s∈{4}, (17; 32; 32, 34) s∈{4}, (17; 32; 34, 32) s∈{4}, (17; 32; 34, 34) s∈{4}, (19; 22; 22, 56) s∈{4}, (19; 32; 34, 36) s∈{4}, (19; 32; 36, 34) s∈{4}, (19; 32; 36, 36) s∈{4}, (23; 20; 22, 68) s∈{4}, (23; 20; 22, 70) s∈{4}, (23; 20; 22, 72) s∈{4}, (23; 22; 24, 62) s∈{4}, (23; 22; 24, 64) s∈{4}, (23; 24; 26, 58) s∈{4}, (23; 24; 26, 60) s∈{4}, (23; 26; 28, 54) s∈{4}, (23; 26; 30, 50) s∈{4}, (23; 26; 30, 52) s∈{4}, (23; 26; 30, 54) s∈{4}, (23; 28; 32, 46) s∈{4}, (23; 28; 32, 48) s∈{4}, (23; 30; 34, 44) s∈{4}, (23; 30; 36, 42) s∈{4}, (23; 30; 36, 44) s∈{4}, (23; 32; 38, 40) s∈{4}, (23; 32; 40, 38) s∈{4}, (23; 32; 40, 40) s∈{4}.

**q = 13 (φ = 12).**  13-(1,52): none (Hermite: 75); 13-(2,40): none (Hermite: 75); 13-(3,28): none (Hermite: 75); 13-(4,16): none (Hermite: 75); 13-(5,4): 17 targets: (13; 23; 20, 42) s∈{4}, (13; 25; 22, 38) s∈{4}, (13; 26; 22, 38) s∈{4}, (13; 27; 24, 36) s∈{4}, (13; 29; 26, 32) s∈{4}, (13; 29; 26, 34) s∈{4}, (13; 30; 26, 32) s∈{3,4}, (13; 31; 28, 30) s∈{4}, (13; 32; 28, 30) s∈{3,4}, (13; 32; 30, 28) s∈{3,4}, (13; 32; 30, 30) s∈{3,4}, (17; 32; 32, 34) s∈{3}, (17; 32; 34, 32) s∈{3}, (17; 32; 34, 34) s∈{3}, (23; 32; 38, 40) s∈{3}, (23; 32; 40, 38) s∈{3}, (23; 32; 40, 40) s∈{3}.

**q = 17 (φ = 16).**  17-(1,48): none (Hermite: 75); 17-(2,32): none (Hermite: 75); 17-(3,16): none (Hermite: 75); 17-(4,0): 30 targets: (5; 32; 18, 18) s∈{0}, (11; 32; 26, 28) s∈{0}, (11; 32; 28, 26) s∈{0}, (11; 32; 28, 28) s∈{0}, (13; 32; 28, 30) s∈{0}, (13; 32; 30, 28) s∈{0}, (13; 32; 30, 30) s∈{0}, (17; 18; 18, 62) s∈{0}, (17; 20; 20, 56) s∈{0}, (17; 20; 20, 58) s∈{0}, (17; 22; 22, 50) s∈{0}, (17; 22; 22, 52) s∈{0}, (17; 24; 24, 46) s∈{0}, (17; 24; 24, 48) s∈{0}, (17; 26; 26, 42) s∈{0}, (17; 26; 26, 44) s∈{0}, (17; 28; 28, 40) s∈{0}, (17; 30; 30, 38) s∈{0}, (17; 30; 32, 34) s∈{0}, (17; 30; 32, 36) s∈{0}, (17; 30; 32, 38) s∈{0}, (17; 32; 32, 34) s∈{0}, (17; 32; 34, 32) s∈{0}, (17; 32; 34, 34) s∈{0}, (19; 32; 34, 36) s∈{0}, (19; 32; 36, 34) s∈{0}, (19; 32; 36, 36) s∈{0}, (23; 32; 38, 40) s∈{0}, (23; 32; 40, 38) s∈{0}, (23; 32; 40, 40) s∈{0}.

## 5. Hermitian structures of rank ≤ 2 over cyclotomic fields

A target L is a Hermitian ℤ[ζ_m]-lattice of rank r = 64/φ(m) iff it has an automorphism σ of order m (or 2m, m odd) with minimal polynomial Φ_m.  Fields (conductor m): φ(m) = 32: 51, 64, 68, 80, 96, 120 (rank 2); φ(m) = 64: 85, 128, 136, 160, 192, 204, 240 (rank 1, ideal lattices).  Necessary: (a) some integral theta series of the family is ≡ 0 mod lcm(2, m) (T0); (b) every odd prime q | m has a surviving fixed-point-free type q-(64/(q−1), 0)-0 (σ^(m/q) acts without fixed points); (c) for p ∤ m the pattern condition (Lemmas C, D, P) on L^#/L ≅ ⊕ (O/𝔭)^(a_𝔭) of order p^k (for m = 64, 128 no parity condition).

| m | φ(m) | rank | std_mass(m, r) | pass T0 | + (b) | p ∤ m: pattern survivors (by level) | p ∣ m: survivors of (a), (b) (by level) | (5; 32; 18, 18)? |
|---|---|---|---|---|---|---|---|---|
| 51 | 32 | 2 | 10^6.56 | 21 | 21 | p = 5: 1, p = 11: 3, p = 13: 3, p = 19: 3, p = 23: 3 | p = 17: 8 | unramified |
| 64 | 32 | 2 | 10^9.98 (base) | 18 | 18 | p = 5: 1, p = 11: 3, p = 13: 3, p = 17: 5, p = 19: 3, p = 23: 3 | – | unramified |
| 68 | 32 | 2 | 10^8.45 | 30 | 30 | p = 5: 1, p = 11: 3, p = 13: 3, p = 19: 3, p = 23: 3 | p = 17: 17 | unramified |
| 80 | 32 | 2 | 10^7.54 | 22 | 22 | p = 11: 4, p = 13: 3, p = 17: 5, p = 19: 4, p = 23: 5 | p = 5: 1 | 5 ramified |
| 85 | 64 | 1 | 10^1.56 | 18 | 18 | p = 11: 3, p = 13: 3, p = 19: 3, p = 23: 3 | p = 5: 1, p = 17: 5 | 5 ramified |
| 96 | 32 | 2 | 10^8.18 | 23 | 23 | p = 5: 1, p = 11: 3, p = 13: 3, p = 17: 8, p = 19: 3, p = 23: 5 | – | unramified |
| 120 | 32 | 2 | 10^5.74 | 27 | 27 | p = 11: 5, p = 13: 3, p = 17: 5, p = 19: 8, p = 23: 5 | p = 5: 1 | 5 ramified |
| 128 | 64 | 1 | 10^3.75 (base) | 6 | 6 | p = 17: 3, p = 23: 3 | – | no (fails T0) |
| 136 | 64 | 1 | 10^2.91 | 30 | 30 | p = 5: 1, p = 11: 3, p = 13: 3, p = 19: 3, p = 23: 3 | p = 17: 17 | unramified |
| 160 | 64 | 1 | 10^2.29 | 20 | 20 | p = 11: 3, p = 13: 3, p = 17: 5, p = 19: 3, p = 23: 5 | p = 5: 1 | 5 ramified |
| 192 | 64 | 1 | 10^2.50 | 18 | 18 | p = 5: 1, p = 11: 3, p = 13: 3, p = 17: 5, p = 19: 3, p = 23: 3 | – | unramified |
| 204 | 64 | 1 | 10^1.88 | 21 | 21 | p = 5: 1, p = 11: 3, p = 13: 3, p = 19: 3, p = 23: 3 | p = 17: 8 | unramified |
| 240 | 64 | 1 | 10^1.43 | 22 | 22 | p = 11: 4, p = 13: 3, p = 17: 5, p = 19: 4, p = 23: 5 | p = 5: 1 | 5 ramified |

For m = 64, 128 (K/K⁺ ramified at 2) 'std_mass' is only the base mass (the local factor at the prime over 2 is not computed); it is marked '(base)' and such genera are listed separately below.

### Masses, p ∤ m

Mass of the genus (one genus per pattern (a_𝔭)) = standard mass × local factor at p (Gaussian binomials for split pairs, unitary analogues for primes inert over K⁺); the standard mass 2^(1 − r φ(m)/2) Π_(j ≤ r) |L_(K⁺)(1 − j, χ^j)| uses exact L-values (scripts/aut_types.py; checked on complete genera).  Number of classes ≥ mass·lcm(2, m) (Aut ⊇ μ_lcm(2,m)): an estimate, marked ≈.  Rank 1: the unitary group of every lattice is μ_K, so mass·|μ_K| is the exact number of Hermitian classes (section 7).

| target | m | rank | p in ℚ(ζ_m) | patterns | standard mass | mass (smallest pattern) | mass (all patterns) | classes ≳ |
|---|---|---|---|---|---|---|---|---|
| (5; 32; 18, 18) | 51 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^6.56 | 10^17.75 | 10^17.75 | 10^19.8 |
| (11; 32; 26, 28) | 51 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^6.56 | 10^23.22 | 10^23.22 | 10^25.2 |
| (11; 32; 28, 26) | 51 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^6.56 | 10^23.22 | 10^23.22 | 10^25.2 |
| (11; 32; 28, 28) | 51 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^6.56 | 10^23.22 | 10^23.22 | 10^25.2 |
| (13; 32; 28, 30) | 51 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^6.56 | 10^6.56 | 10^24.39 | 10^8.6 |
| (13; 32; 30, 28) | 51 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^6.56 | 10^6.56 | 10^24.39 | 10^8.6 |
| (13; 32; 30, 30) | 51 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^6.56 | 10^6.56 | 10^24.39 | 10^8.6 |
| (19; 32; 34, 36) | 51 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^6.56 | 10^6.56 | 10^27.02 | 10^8.6 |
| (19; 32; 36, 34) | 51 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^6.56 | 10^6.56 | 10^27.02 | 10^8.6 |
| (19; 32; 36, 36) | 51 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^6.56 | 10^6.56 | 10^27.02 | 10^8.6 |
| (23; 32; 38, 40) | 51 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^6.56 | 10^28.35 | 10^28.35 | 10^30.4 |
| (23; 32; 40, 38) | 51 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^6.56 | 10^28.35 | 10^28.35 | 10^30.4 |
| (23; 32; 40, 40) | 51 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^6.56 | 10^28.35 | 10^28.35 | 10^30.4 |
| (5; 32; 18, 18) | 64 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^9.98 (base) | 10^21.17 | 10^21.17 | 10^23.0 |
| (11; 32; 26, 28) | 64 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^9.98 (base) | 10^26.64 | 10^26.64 | 10^28.5 |
| (11; 32; 28, 26) | 64 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^9.98 (base) | 10^26.64 | 10^26.64 | 10^28.5 |
| (11; 32; 28, 28) | 64 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^9.98 (base) | 10^26.64 | 10^26.64 | 10^28.5 |
| (13; 32; 28, 30) | 64 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^9.98 (base) | 10^27.80 | 10^27.80 | 10^29.6 |
| (13; 32; 30, 28) | 64 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^9.98 (base) | 10^27.80 | 10^27.80 | 10^29.6 |
| (13; 32; 30, 30) | 64 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^9.98 (base) | 10^27.80 | 10^27.80 | 10^29.6 |
| (17; 24; 24, 46) | 64 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^9.98 (base) | 10^14.90 | 10^25.35 | 10^16.7 |
| (17; 24; 24, 48) | 64 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^9.98 (base) | 10^14.90 | 10^25.35 | 10^16.7 |
| (17; 32; 32, 34) | 64 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^9.98 (base) | 10^9.98 | 10^29.67 | 10^11.8 |
| (17; 32; 34, 32) | 64 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^9.98 (base) | 10^9.98 | 10^29.67 | 10^11.8 |
| (17; 32; 34, 34) | 64 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^9.98 (base) | 10^9.98 | 10^29.67 | 10^11.8 |
| (19; 32; 34, 36) | 64 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^9.98 (base) | 10^30.44 | 10^30.44 | 10^32.2 |
| (19; 32; 36, 34) | 64 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^9.98 (base) | 10^30.44 | 10^30.44 | 10^32.2 |
| (19; 32; 36, 36) | 64 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^9.98 (base) | 10^30.44 | 10^30.44 | 10^32.2 |
| (23; 32; 38, 40) | 64 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^9.98 (base) | 10^9.98 | 10^31.77 | 10^11.8 |
| (23; 32; 40, 38) | 64 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^9.98 (base) | 10^9.98 | 10^31.77 | 10^11.8 |
| (23; 32; 40, 40) | 64 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^9.98 (base) | 10^9.98 | 10^31.77 | 10^11.8 |
| (5; 32; 18, 18) | 68 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^8.45 | 10^19.63 | 10^19.63 | 10^21.5 |
| (11; 32; 26, 28) | 68 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^8.45 | 10^25.11 | 10^25.11 | 10^26.9 |
| (11; 32; 28, 26) | 68 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^8.45 | 10^25.11 | 10^25.11 | 10^26.9 |
| (11; 32; 28, 28) | 68 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^8.45 | 10^25.11 | 10^25.11 | 10^26.9 |
| (13; 32; 28, 30) | 68 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^8.45 | 10^8.45 | 10^26.27 | 10^10.3 |
| (13; 32; 30, 28) | 68 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^8.45 | 10^8.45 | 10^26.27 | 10^10.3 |
| (13; 32; 30, 30) | 68 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^8.45 | 10^8.45 | 10^26.27 | 10^10.3 |
| (19; 32; 34, 36) | 68 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.45 | 10^8.45 | 10^28.91 | 10^10.3 |
| (19; 32; 36, 34) | 68 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.45 | 10^8.45 | 10^28.91 | 10^10.3 |
| (19; 32; 36, 36) | 68 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.45 | 10^8.45 | 10^28.91 | 10^10.3 |
| (23; 32; 38, 40) | 68 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^8.45 | 10^30.23 | 10^30.23 | 10^32.1 |
| (23; 32; 40, 38) | 68 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^8.45 | 10^30.23 | 10^30.23 | 10^32.1 |
| (23; 32; 40, 40) | 68 | 2 | f = 16, 1 conjugate pair(s) | (1,) | 10^8.45 | 10^30.23 | 10^30.23 | 10^32.1 |
| (11; 24; 20, 36) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^7.54 | 10^11.71 | 10^20.64 | 10^13.6 |
| (11; 32; 26, 28) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^24.20 | 10^9.4 |
| (11; 32; 28, 26) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^24.20 | 10^9.4 |
| (11; 32; 28, 28) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^24.20 | 10^9.4 |
| (13; 32; 28, 30) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^25.36 | 10^9.4 |
| (13; 32; 30, 28) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^25.36 | 10^9.4 |
| (13; 32; 30, 30) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^25.36 | 10^9.4 |
| (17; 24; 24, 46) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^7.54 | 10^12.46 | 10^22.91 | 10^14.4 |
| (17; 24; 24, 48) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^7.54 | 10^12.46 | 10^22.91 | 10^14.4 |
| (17; 32; 32, 34) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^27.23 | 10^9.4 |
| (17; 32; 34, 32) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^27.23 | 10^9.4 |
| (17; 32; 34, 34) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^27.23 | 10^9.4 |
| (19; 24; 24, 52) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^7.54 | 10^12.65 | 10^23.49 | 10^14.6 |
| (19; 32; 34, 36) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^28.00 | 10^9.4 |
| (19; 32; 36, 34) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^28.00 | 10^9.4 |
| (19; 32; 36, 36) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^28.00 | 10^9.4 |
| (23; 24; 26, 58) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^7.54 | 10^12.99 | 10^24.48 | 10^14.9 |
| (23; 24; 26, 60) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^7.54 | 10^12.99 | 10^24.48 | 10^14.9 |
| (23; 32; 38, 40) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^29.33 | 10^9.4 |
| (23; 32; 40, 38) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^29.33 | 10^9.4 |
| (23; 32; 40, 40) | 80 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^7.54 | 10^7.54 | 10^29.33 | 10^9.4 |
| (11; 32; 26, 28) | 85 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.56 | 10^1.56 | 10^1.86 | 10^3.8 |
| (11; 32; 28, 26) | 85 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.56 | 10^1.56 | 10^1.86 | 10^3.8 |
| (11; 32; 28, 28) | 85 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.56 | 10^1.56 | 10^1.86 | 10^3.8 |
| (13; 32; 28, 30) | 85 | 1 | f = 4, 16 inert over K⁺ (norm 13^2) | (0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1) …(12870) | 10^1.56 | 10^1.56 | 10^5.67 | 10^3.8 |
| (13; 32; 30, 28) | 85 | 1 | f = 4, 16 inert over K⁺ (norm 13^2) | (0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1) …(12870) | 10^1.56 | 10^1.56 | 10^5.67 | 10^3.8 |
| (13; 32; 30, 30) | 85 | 1 | f = 4, 16 inert over K⁺ (norm 13^2) | (0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1); (0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1) …(12870) | 10^1.56 | 10^1.56 | 10^5.67 | 10^3.8 |
| (19; 32; 34, 36) | 85 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^1.56 | 10^1.56 | 10^2.34 | 10^3.8 |
| (19; 32; 36, 34) | 85 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^1.56 | 10^1.56 | 10^2.34 | 10^3.8 |
| (19; 32; 36, 36) | 85 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^1.56 | 10^1.56 | 10^2.34 | 10^3.8 |
| (23; 32; 38, 40) | 85 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.56 | 10^1.56 | 10^1.86 | 10^3.8 |
| (23; 32; 40, 38) | 85 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.56 | 10^1.56 | 10^1.86 | 10^3.8 |
| (23; 32; 40, 40) | 85 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.56 | 10^1.56 | 10^1.86 | 10^3.8 |
| (5; 32; 18, 18) | 96 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.18 | 10^8.18 | 10^19.36 | 10^10.2 |
| (11; 32; 26, 28) | 96 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.18 | 10^8.18 | 10^24.84 | 10^10.2 |
| (11; 32; 28, 26) | 96 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.18 | 10^8.18 | 10^24.84 | 10^10.2 |
| (11; 32; 28, 28) | 96 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.18 | 10^8.18 | 10^24.84 | 10^10.2 |
| (13; 32; 28, 30) | 96 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.18 | 10^8.18 | 10^26.00 | 10^10.2 |
| (13; 32; 30, 28) | 96 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.18 | 10^8.18 | 10^26.00 | 10^10.2 |
| (13; 32; 30, 30) | 96 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.18 | 10^8.18 | 10^26.00 | 10^10.2 |
| (17; 20; 20, 56) | 96 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 2, 2); (0, 0, 0, 0, 0, 2, 1, 2); (0, 0, 0, 0, 0, 2, 2, 1); (0, 0, 0, 0, 1, 0, 2, 2); (0, 0, 0, 0, 1, 1, 1, 2); (0, 0, 0, 0, 1, 1, 2, 1) …(504) | 10^8.18 | 10^10.64 | 10^22.24 | 10^12.6 |
| (17; 20; 20, 58) | 96 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 2, 2); (0, 0, 0, 0, 0, 2, 1, 2); (0, 0, 0, 0, 0, 2, 2, 1); (0, 0, 0, 0, 1, 0, 2, 2); (0, 0, 0, 0, 1, 1, 1, 2); (0, 0, 0, 0, 1, 1, 2, 1) …(504) | 10^8.18 | 10^10.64 | 10^22.24 | 10^12.6 |
| (17; 24; 24, 46) | 96 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 2, 2, 2); (0, 0, 0, 0, 1, 1, 2, 2); (0, 0, 0, 0, 1, 2, 1, 2); (0, 0, 0, 0, 1, 2, 2, 1); (0, 0, 0, 0, 2, 0, 2, 2); (0, 0, 0, 0, 2, 1, 1, 2) …(784) | 10^8.18 | 10^8.18 | 10^24.40 | 10^10.2 |
| (17; 24; 24, 48) | 96 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 2, 2, 2); (0, 0, 0, 0, 1, 1, 2, 2); (0, 0, 0, 0, 1, 2, 1, 2); (0, 0, 0, 0, 1, 2, 2, 1); (0, 0, 0, 0, 2, 0, 2, 2); (0, 0, 0, 0, 2, 1, 1, 2) …(784) | 10^8.18 | 10^8.18 | 10^24.40 | 10^10.2 |
| (17; 28; 28, 40) | 96 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 2, 2, 2); (0, 0, 0, 0, 2, 1, 2, 2); (0, 0, 0, 0, 2, 2, 1, 2); (0, 0, 0, 0, 2, 2, 2, 1); (0, 0, 0, 1, 0, 2, 2, 2); (0, 0, 0, 1, 1, 1, 2, 2) …(1016) | 10^8.18 | 10^10.64 | 10^26.32 | 10^12.6 |
| (17; 32; 32, 34) | 96 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 2, 2, 2, 2); (0, 0, 0, 1, 1, 2, 2, 2); (0, 0, 0, 1, 2, 1, 2, 2); (0, 0, 0, 1, 2, 2, 1, 2); (0, 0, 0, 1, 2, 2, 2, 1); (0, 0, 0, 2, 0, 2, 2, 2) …(1107) | 10^8.18 | 10^8.18 | 10^27.88 | 10^10.2 |
| (17; 32; 34, 32) | 96 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 2, 2, 2, 2); (0, 0, 0, 1, 1, 2, 2, 2); (0, 0, 0, 1, 2, 1, 2, 2); (0, 0, 0, 1, 2, 2, 1, 2); (0, 0, 0, 1, 2, 2, 2, 1); (0, 0, 0, 2, 0, 2, 2, 2) …(1107) | 10^8.18 | 10^8.18 | 10^27.88 | 10^10.2 |
| (17; 32; 34, 34) | 96 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 2, 2, 2, 2); (0, 0, 0, 1, 1, 2, 2, 2); (0, 0, 0, 1, 2, 1, 2, 2); (0, 0, 0, 1, 2, 2, 1, 2); (0, 0, 0, 1, 2, 2, 2, 1); (0, 0, 0, 2, 0, 2, 2, 2) …(1107) | 10^8.18 | 10^8.18 | 10^27.88 | 10^10.2 |
| (19; 32; 34, 36) | 96 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.18 | 10^8.18 | 10^28.64 | 10^10.2 |
| (19; 32; 36, 34) | 96 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.18 | 10^8.18 | 10^28.64 | 10^10.2 |
| (19; 32; 36, 36) | 96 | 2 | f = 8, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^8.18 | 10^8.18 | 10^28.64 | 10^10.2 |
| (23; 24; 26, 58) | 96 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^8.18 | 10^13.63 | 10^25.12 | 10^15.6 |
| (23; 24; 26, 60) | 96 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^8.18 | 10^13.63 | 10^25.12 | 10^15.6 |
| (23; 32; 38, 40) | 96 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^8.18 | 10^8.18 | 10^29.97 | 10^10.2 |
| (23; 32; 40, 38) | 96 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^8.18 | 10^8.18 | 10^29.97 | 10^10.2 |
| (23; 32; 40, 40) | 96 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^8.18 | 10^8.18 | 10^29.97 | 10^10.2 |
| (11; 24; 20, 36) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 2, 2, 2); (0, 0, 0, 0, 1, 1, 2, 2); (0, 0, 0, 0, 1, 2, 1, 2); (0, 0, 0, 0, 1, 2, 2, 1); (0, 0, 0, 0, 2, 0, 2, 2); (0, 0, 0, 0, 2, 1, 1, 2) …(784) | 10^5.74 | 10^5.74 | 10^19.71 | 10^7.8 |
| (11; 28; 22, 32) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 2, 2, 2); (0, 0, 0, 0, 2, 1, 2, 2); (0, 0, 0, 0, 2, 2, 1, 2); (0, 0, 0, 0, 2, 2, 2, 1); (0, 0, 0, 1, 0, 2, 2, 2); (0, 0, 0, 1, 1, 1, 2, 2) …(1016) | 10^5.74 | 10^7.83 | 10^21.25 | 10^9.9 |
| (11; 32; 26, 28) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 2, 2, 2, 2); (0, 0, 0, 1, 1, 2, 2, 2); (0, 0, 0, 1, 2, 1, 2, 2); (0, 0, 0, 1, 2, 2, 1, 2); (0, 0, 0, 1, 2, 2, 2, 1); (0, 0, 0, 2, 0, 2, 2, 2) …(1107) | 10^5.74 | 10^5.74 | 10^22.43 | 10^7.8 |
| (11; 32; 28, 26) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 2, 2, 2, 2); (0, 0, 0, 1, 1, 2, 2, 2); (0, 0, 0, 1, 2, 1, 2, 2); (0, 0, 0, 1, 2, 2, 1, 2); (0, 0, 0, 1, 2, 2, 2, 1); (0, 0, 0, 2, 0, 2, 2, 2) …(1107) | 10^5.74 | 10^5.74 | 10^22.43 | 10^7.8 |
| (11; 32; 28, 28) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 2, 2, 2, 2); (0, 0, 0, 1, 1, 2, 2, 2); (0, 0, 0, 1, 2, 1, 2, 2); (0, 0, 0, 1, 2, 2, 1, 2); (0, 0, 0, 1, 2, 2, 2, 1); (0, 0, 0, 2, 0, 2, 2, 2) …(1107) | 10^5.74 | 10^5.74 | 10^22.43 | 10^7.8 |
| (13; 32; 28, 30) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^5.74 | 10^5.74 | 10^23.56 | 10^7.8 |
| (13; 32; 30, 28) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^5.74 | 10^5.74 | 10^23.56 | 10^7.8 |
| (13; 32; 30, 30) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^5.74 | 10^5.74 | 10^23.56 | 10^7.8 |
| (17; 24; 24, 46) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^5.74 | 10^10.66 | 10^21.11 | 10^12.7 |
| (17; 24; 24, 48) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^5.74 | 10^10.66 | 10^21.11 | 10^12.7 |
| (17; 32; 32, 34) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^5.74 | 10^5.74 | 10^25.43 | 10^7.8 |
| (17; 32; 34, 32) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^5.74 | 10^5.74 | 10^25.43 | 10^7.8 |
| (17; 32; 34, 34) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^5.74 | 10^5.74 | 10^25.43 | 10^7.8 |
| (19; 20; 20, 62) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 2, 2); (0, 0, 0, 0, 0, 2, 1, 2); (0, 0, 0, 0, 0, 2, 2, 1); (0, 0, 0, 0, 1, 0, 2, 2); (0, 0, 0, 0, 1, 1, 1, 2); (0, 0, 0, 0, 1, 1, 2, 1) …(504) | 10^5.74 | 10^8.30 | 10^20.28 | 10^10.4 |
| (19; 24; 24, 52) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 2, 2, 2); (0, 0, 0, 0, 1, 1, 2, 2); (0, 0, 0, 0, 1, 2, 1, 2); (0, 0, 0, 0, 1, 2, 2, 1); (0, 0, 0, 0, 2, 0, 2, 2); (0, 0, 0, 0, 2, 1, 1, 2) …(784) | 10^5.74 | 10^5.74 | 10^22.54 | 10^7.8 |
| (19; 28; 28, 44) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 2, 2, 2); (0, 0, 0, 0, 2, 1, 2, 2); (0, 0, 0, 0, 2, 2, 1, 2); (0, 0, 0, 0, 2, 2, 2, 1); (0, 0, 0, 1, 0, 2, 2, 2); (0, 0, 0, 1, 1, 1, 2, 2) …(1016) | 10^5.74 | 10^8.30 | 10^24.56 | 10^10.4 |
| (19; 28; 30, 42) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 2, 2, 2); (0, 0, 0, 0, 2, 1, 2, 2); (0, 0, 0, 0, 2, 2, 1, 2); (0, 0, 0, 0, 2, 2, 2, 1); (0, 0, 0, 1, 0, 2, 2, 2); (0, 0, 0, 1, 1, 1, 2, 2) …(1016) | 10^5.74 | 10^8.30 | 10^24.56 | 10^10.4 |
| (19; 28; 30, 44) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 2, 2, 2); (0, 0, 0, 0, 2, 1, 2, 2); (0, 0, 0, 0, 2, 2, 1, 2); (0, 0, 0, 0, 2, 2, 2, 1); (0, 0, 0, 1, 0, 2, 2, 2); (0, 0, 0, 1, 1, 1, 2, 2) …(1016) | 10^5.74 | 10^8.30 | 10^24.56 | 10^10.4 |
| (19; 32; 34, 36) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 2, 2, 2, 2); (0, 0, 0, 1, 1, 2, 2, 2); (0, 0, 0, 1, 2, 1, 2, 2); (0, 0, 0, 1, 2, 2, 1, 2); (0, 0, 0, 1, 2, 2, 2, 1); (0, 0, 0, 2, 0, 2, 2, 2) …(1107) | 10^5.74 | 10^5.74 | 10^26.21 | 10^7.8 |
| (19; 32; 36, 34) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 2, 2, 2, 2); (0, 0, 0, 1, 1, 2, 2, 2); (0, 0, 0, 1, 2, 1, 2, 2); (0, 0, 0, 1, 2, 2, 1, 2); (0, 0, 0, 1, 2, 2, 2, 1); (0, 0, 0, 2, 0, 2, 2, 2) …(1107) | 10^5.74 | 10^5.74 | 10^26.21 | 10^7.8 |
| (19; 32; 36, 36) | 120 | 2 | f = 2, 8 conjugate pair(s) | (0, 0, 0, 0, 2, 2, 2, 2); (0, 0, 0, 1, 1, 2, 2, 2); (0, 0, 0, 1, 2, 1, 2, 2); (0, 0, 0, 1, 2, 2, 1, 2); (0, 0, 0, 1, 2, 2, 2, 1); (0, 0, 0, 2, 0, 2, 2, 2) …(1107) | 10^5.74 | 10^5.74 | 10^26.21 | 10^7.8 |
| (23; 24; 26, 58) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^5.74 | 10^11.19 | 10^22.68 | 10^13.3 |
| (23; 24; 26, 60) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 1, 2); (0, 0, 2, 1); (0, 1, 0, 2); (0, 1, 1, 1); (0, 1, 2, 0); (0, 2, 0, 1) …(16) | 10^5.74 | 10^11.19 | 10^22.68 | 10^13.3 |
| (23; 32; 38, 40) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^5.74 | 10^5.74 | 10^27.53 | 10^7.8 |
| (23; 32; 40, 38) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^5.74 | 10^5.74 | 10^27.53 | 10^7.8 |
| (23; 32; 40, 40) | 120 | 2 | f = 4, 4 conjugate pair(s) | (0, 0, 2, 2); (0, 1, 1, 2); (0, 1, 2, 1); (0, 2, 0, 2); (0, 2, 1, 1); (0, 2, 2, 0) …(19) | 10^5.74 | 10^5.74 | 10^27.53 | 10^7.8 |
| (17; 32; 32, 34) | 128 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^3.75 (base) | 10^3.75 | 10^4.53 | 10^5.9 |
| (17; 32; 34, 32) | 128 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^3.75 (base) | 10^3.75 | 10^4.53 | 10^5.9 |
| (17; 32; 34, 34) | 128 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^3.75 (base) | 10^3.75 | 10^4.53 | 10^5.9 |
| (23; 32; 38, 40) | 128 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^3.75 (base) | 10^3.75 | 10^4.05 | 10^5.9 |
| (23; 32; 40, 38) | 128 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^3.75 (base) | 10^3.75 | 10^4.05 | 10^5.9 |
| (23; 32; 40, 40) | 128 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^3.75 (base) | 10^3.75 | 10^4.05 | 10^5.9 |
| (5; 32; 18, 18) | 136 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.91 | 10^2.91 | 10^3.22 | 10^5.0 |
| (11; 32; 26, 28) | 136 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.91 | 10^2.91 | 10^3.22 | 10^5.0 |
| (11; 32; 28, 26) | 136 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.91 | 10^2.91 | 10^3.22 | 10^5.0 |
| (11; 32; 28, 28) | 136 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.91 | 10^2.91 | 10^3.22 | 10^5.0 |
| (13; 32; 28, 30) | 136 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.91 | 10^2.91 | 10^4.76 | 10^5.0 |
| (13; 32; 30, 28) | 136 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.91 | 10^2.91 | 10^4.76 | 10^5.0 |
| (13; 32; 30, 30) | 136 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.91 | 10^2.91 | 10^4.76 | 10^5.0 |
| (19; 32; 34, 36) | 136 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.91 | 10^2.91 | 10^3.69 | 10^5.0 |
| (19; 32; 36, 34) | 136 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.91 | 10^2.91 | 10^3.69 | 10^5.0 |
| (19; 32; 36, 36) | 136 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.91 | 10^2.91 | 10^3.69 | 10^5.0 |
| (23; 32; 38, 40) | 136 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.91 | 10^2.91 | 10^3.22 | 10^5.0 |
| (23; 32; 40, 38) | 136 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.91 | 10^2.91 | 10^3.22 | 10^5.0 |
| (23; 32; 40, 40) | 136 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.91 | 10^2.91 | 10^3.22 | 10^5.0 |
| (11; 32; 26, 28) | 160 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.29 | 10^2.29 | 10^3.07 | 10^4.5 |
| (11; 32; 28, 26) | 160 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.29 | 10^2.29 | 10^3.07 | 10^4.5 |
| (11; 32; 28, 28) | 160 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.29 | 10^2.29 | 10^3.07 | 10^4.5 |
| (13; 32; 28, 30) | 160 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.29 | 10^2.29 | 10^3.07 | 10^4.5 |
| (13; 32; 30, 28) | 160 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.29 | 10^2.29 | 10^3.07 | 10^4.5 |
| (13; 32; 30, 30) | 160 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.29 | 10^2.29 | 10^3.07 | 10^4.5 |
| (17; 24; 24, 46) | 160 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^2.29 | 10^2.29 | 10^4.04 | 10^4.5 |
| (17; 24; 24, 48) | 160 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^2.29 | 10^2.29 | 10^4.04 | 10^4.5 |
| (17; 32; 32, 34) | 160 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.29 | 10^2.29 | 10^4.14 | 10^4.5 |
| (17; 32; 34, 32) | 160 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.29 | 10^2.29 | 10^4.14 | 10^4.5 |
| (17; 32; 34, 34) | 160 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.29 | 10^2.29 | 10^4.14 | 10^4.5 |
| (19; 32; 34, 36) | 160 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.29 | 10^2.29 | 10^3.07 | 10^4.5 |
| (19; 32; 36, 34) | 160 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.29 | 10^2.29 | 10^3.07 | 10^4.5 |
| (19; 32; 36, 36) | 160 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.29 | 10^2.29 | 10^3.07 | 10^4.5 |
| (23; 24; 26, 58) | 160 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^2.29 | 10^2.29 | 10^4.04 | 10^4.5 |
| (23; 24; 26, 60) | 160 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^2.29 | 10^2.29 | 10^4.04 | 10^4.5 |
| (23; 32; 38, 40) | 160 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.29 | 10^2.29 | 10^4.14 | 10^4.5 |
| (23; 32; 40, 38) | 160 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.29 | 10^2.29 | 10^4.14 | 10^4.5 |
| (23; 32; 40, 40) | 160 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.29 | 10^2.29 | 10^4.14 | 10^4.5 |
| (5; 32; 18, 18) | 192 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.50 | 10^2.50 | 10^2.81 | 10^4.8 |
| (11; 32; 26, 28) | 192 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.50 | 10^2.50 | 10^2.81 | 10^4.8 |
| (11; 32; 28, 26) | 192 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.50 | 10^2.50 | 10^2.81 | 10^4.8 |
| (11; 32; 28, 28) | 192 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.50 | 10^2.50 | 10^2.81 | 10^4.8 |
| (13; 32; 28, 30) | 192 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.50 | 10^2.50 | 10^2.81 | 10^4.8 |
| (13; 32; 30, 28) | 192 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.50 | 10^2.50 | 10^2.81 | 10^4.8 |
| (13; 32; 30, 30) | 192 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.50 | 10^2.50 | 10^2.81 | 10^4.8 |
| (17; 24; 24, 46) | 192 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^2.50 | 10^2.50 | 10^4.25 | 10^4.8 |
| (17; 24; 24, 48) | 192 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^2.50 | 10^2.50 | 10^4.25 | 10^4.8 |
| (17; 32; 32, 34) | 192 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.50 | 10^2.50 | 10^4.35 | 10^4.8 |
| (17; 32; 34, 32) | 192 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.50 | 10^2.50 | 10^4.35 | 10^4.8 |
| (17; 32; 34, 34) | 192 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^2.50 | 10^2.50 | 10^4.35 | 10^4.8 |
| (19; 32; 34, 36) | 192 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.50 | 10^2.50 | 10^2.81 | 10^4.8 |
| (19; 32; 36, 34) | 192 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.50 | 10^2.50 | 10^2.81 | 10^4.8 |
| (19; 32; 36, 36) | 192 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^2.50 | 10^2.50 | 10^2.81 | 10^4.8 |
| (23; 32; 38, 40) | 192 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.50 | 10^2.50 | 10^3.28 | 10^4.8 |
| (23; 32; 40, 38) | 192 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.50 | 10^2.50 | 10^3.28 | 10^4.8 |
| (23; 32; 40, 40) | 192 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^2.50 | 10^2.50 | 10^3.28 | 10^4.8 |
| (5; 32; 18, 18) | 204 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.88 | 10^1.88 | 10^2.18 | 10^4.2 |
| (11; 32; 26, 28) | 204 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.88 | 10^1.88 | 10^2.18 | 10^4.2 |
| (11; 32; 28, 26) | 204 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.88 | 10^1.88 | 10^2.18 | 10^4.2 |
| (11; 32; 28, 28) | 204 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.88 | 10^1.88 | 10^2.18 | 10^4.2 |
| (13; 32; 28, 30) | 204 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.88 | 10^1.88 | 10^3.72 | 10^4.2 |
| (13; 32; 30, 28) | 204 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.88 | 10^1.88 | 10^3.72 | 10^4.2 |
| (13; 32; 30, 30) | 204 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.88 | 10^1.88 | 10^3.72 | 10^4.2 |
| (19; 32; 34, 36) | 204 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^1.88 | 10^1.88 | 10^2.66 | 10^4.2 |
| (19; 32; 36, 34) | 204 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^1.88 | 10^1.88 | 10^2.66 | 10^4.2 |
| (19; 32; 36, 36) | 204 | 1 | f = 8, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^1.88 | 10^1.88 | 10^2.66 | 10^4.2 |
| (23; 32; 38, 40) | 204 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.88 | 10^1.88 | 10^2.18 | 10^4.2 |
| (23; 32; 40, 38) | 204 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.88 | 10^1.88 | 10^2.18 | 10^4.2 |
| (23; 32; 40, 40) | 204 | 1 | f = 16, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^1.88 | 10^1.88 | 10^2.18 | 10^4.2 |
| (11; 24; 20, 36) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^1.43 | 10^1.43 | 10^3.17 | 10^3.8 |
| (11; 32; 26, 28) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (11; 32; 28, 26) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (11; 32; 28, 28) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (13; 32; 28, 30) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (13; 32; 30, 28) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (13; 32; 30, 30) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (17; 24; 24, 46) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^1.43 | 10^1.43 | 10^3.17 | 10^3.8 |
| (17; 24; 24, 48) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^1.43 | 10^1.43 | 10^3.17 | 10^3.8 |
| (17; 32; 32, 34) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (17; 32; 34, 32) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (17; 32; 34, 34) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (19; 24; 24, 52) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^1.43 | 10^1.43 | 10^3.17 | 10^3.8 |
| (19; 32; 34, 36) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (19; 32; 36, 34) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (19; 32; 36, 36) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (23; 24; 26, 58) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^1.43 | 10^1.43 | 10^3.17 | 10^3.8 |
| (23; 24; 26, 60) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 0, 1, 1, 1); (0, 0, 0, 0, 1, 0, 1, 1); (0, 0, 0, 0, 1, 1, 0, 1); (0, 0, 0, 0, 1, 1, 1, 0); (0, 0, 0, 1, 0, 0, 1, 1); (0, 0, 0, 1, 0, 1, 0, 1) …(56) | 10^1.43 | 10^1.43 | 10^3.17 | 10^3.8 |
| (23; 32; 38, 40) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (23; 32; 40, 38) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |
| (23; 32; 40, 40) | 240 | 1 | f = 4, 8 conjugate pair(s) | (0, 0, 0, 0, 1, 1, 1, 1); (0, 0, 0, 1, 0, 1, 1, 1); (0, 0, 0, 1, 1, 0, 1, 1); (0, 0, 0, 1, 1, 1, 0, 1); (0, 0, 0, 1, 1, 1, 1, 0); (0, 0, 1, 0, 0, 1, 1, 1) …(70) | 10^1.43 | 10^1.43 | 10^3.27 | 10^3.8 |

### p ∣ m (p ramified in ℚ(ζ_m))

p = (𝔓₁⋯𝔓_g)^e in ℚ(ζ_m) (residue degree f).  K/K⁺ is unramified at every finite prime (m is not a prime power), so Lemma P applies with right-hand side 0 at the primes over p fixed by conjugation.  **Rank 1:** L^#/L ≅ O/𝔞 with 𝔞 = 𝔞̄ ∣ (p) (pL* ⊆ L), N𝔞 = p^k; 𝔞 = Π 𝔓_i^(c_i), 0 ≤ c_i ≤ e.  When 𝔞 = 𝔠𝔠̄ (always for conjugate pairs, and for fixed primes with even c_i) the map L ↦ 𝔠⁻¹L is a bijection onto the even unimodular ideal lattices (b even because K/K⁺ is unramified at 2), so the genus has mass std_mass(m, 1) and exactly std_mass(m, 1)·|μ_K| = h⁻(m) Hermitian classes (section 7).  For the 5-modular target (k = 32, p = 5) with 𝔞 = (√5): L = (J, b_(βa₀)) with M = (J, b_(a₀)) even unimodular and β = 2 − ζ₅ − ζ₅⁻¹ totally positive.  **Rank 2:** only the √p-modular genus (L^# = (√p)⁻¹L, equivalent to the unimodular genus by scaling) is evaluated; other local types at 𝔓 | p are not.

| target | m | rank | p = (𝔓₁…𝔓_g)^e | f | 𝔓 fixed by conj. | patterns (c_i) (rank 1) | mass of each genus | Hermitian classes per genus |
|---|---|---|---|---|---|---|---|---|
| (17; 20; 20, 56) | 51 | 2 | g = 1, e = 16 | 2 | yes | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 20; 20, 58) | 51 | 2 | g = 1, e = 16 | 2 | yes | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 24; 24, 46) | 51 | 2 | g = 1, e = 16 | 2 | yes | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 24; 24, 48) | 51 | 2 | g = 1, e = 16 | 2 | yes | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 28; 28, 40) | 51 | 2 | g = 1, e = 16 | 2 | yes | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 32; 32, 34) | 51 | 2 | g = 1, e = 16 | 2 | yes | – | √p-modular genus: 10^6.56; other local types not computed | – |
| (17; 32; 34, 32) | 51 | 2 | g = 1, e = 16 | 2 | yes | – | √p-modular genus: 10^6.56; other local types not computed | – |
| (17; 32; 34, 34) | 51 | 2 | g = 1, e = 16 | 2 | yes | – | √p-modular genus: 10^6.56; other local types not computed | – |
| (17; 18; 18, 62) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 20; 20, 56) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 20; 20, 58) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 22; 22, 50) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 22; 22, 52) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 24; 24, 46) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 24; 24, 48) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 26; 26, 42) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 26; 26, 44) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 28; 28, 40) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 30; 30, 38) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 30; 32, 34) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 30; 32, 36) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 30; 32, 38) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus impossible (2k ≠ 64); local factor not computed | – |
| (17; 32; 32, 34) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus: 10^8.45; other local types not computed | – |
| (17; 32; 34, 32) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus: 10^8.45; other local types not computed | – |
| (17; 32; 34, 34) | 68 | 2 | g = 2, e = 16 | 1 | no | – | √p-modular genus: 10^8.45; other local types not computed | – |
| (5; 32; 18, 18) | 80 | 2 | g = 2, e = 4 | 4 | no | – | √p-modular genus: 10^7.54; other local types not computed | – |
| (5; 32; 18, 18) | 85 | 1 | g = 1, e = 4 | 16 | yes | (2,) (forced: 𝔞 = (√5)) | 73/2 ≈ 10^1.56 | 6205 |
| (17; 24; 24, 46) | 85 | 1 | g = 1, e = 16 | 4 | yes | (6,) | 73/2 ≈ 10^1.56 | 6205 |
| (17; 24; 24, 48) | 85 | 1 | g = 1, e = 16 | 4 | yes | (6,) | 73/2 ≈ 10^1.56 | 6205 |
| (17; 32; 32, 34) | 85 | 1 | g = 1, e = 16 | 4 | yes | (8,) (forced: 𝔞 = (√17)) | 73/2 ≈ 10^1.56 | 6205 |
| (17; 32; 34, 32) | 85 | 1 | g = 1, e = 16 | 4 | yes | (8,) (forced: 𝔞 = (√17)) | 73/2 ≈ 10^1.56 | 6205 |
| (17; 32; 34, 34) | 85 | 1 | g = 1, e = 16 | 4 | yes | (8,) (forced: 𝔞 = (√17)) | 73/2 ≈ 10^1.56 | 6205 |
| (5; 32; 18, 18) | 120 | 2 | g = 4, e = 4 | 2 | no | – | √p-modular genus: 10^5.74; other local types not computed | – |
| (17; 18; 18, 62) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 9); (1, 8); (2, 7); (3, 6); (4, 5); (5, 4); (6, 3); (7, 2); (8, 1); (9, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 20; 20, 56) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 10); (1, 9); (2, 8); (3, 7); (4, 6); (5, 5); (6, 4); (7, 3); (8, 2); (9, 1); (10, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 20; 20, 58) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 10); (1, 9); (2, 8); (3, 7); (4, 6); (5, 5); (6, 4); (7, 3); (8, 2); (9, 1); (10, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 22; 22, 50) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 11); (1, 10); (2, 9); (3, 8); (4, 7); (5, 6); (6, 5); (7, 4); (8, 3); (9, 2); (10, 1); (11, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 22; 22, 52) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 11); (1, 10); (2, 9); (3, 8); (4, 7); (5, 6); (6, 5); (7, 4); (8, 3); (9, 2); (10, 1); (11, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 24; 24, 46) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 12); (1, 11); (2, 10); (3, 9); (4, 8); (5, 7); (6, 6); (7, 5); (8, 4); (9, 3); (10, 2); (11, 1); (12, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 24; 24, 48) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 12); (1, 11); (2, 10); (3, 9); (4, 8); (5, 7); (6, 6); (7, 5); (8, 4); (9, 3); (10, 2); (11, 1); (12, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 26; 26, 42) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 13); (1, 12); (2, 11); (3, 10); (4, 9); (5, 8); (6, 7); (7, 6); (8, 5); (9, 4); (10, 3); (11, 2); (12, 1); (13, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 26; 26, 44) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 13); (1, 12); (2, 11); (3, 10); (4, 9); (5, 8); (6, 7); (7, 6); (8, 5); (9, 4); (10, 3); (11, 2); (12, 1); (13, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 28; 28, 40) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 14); (1, 13); (2, 12); (3, 11); (4, 10); (5, 9); (6, 8); (7, 7); (8, 6); (9, 5); (10, 4); (11, 3); (12, 2); (13, 1); (14, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 30; 30, 38) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 15); (1, 14); (2, 13); (3, 12); (4, 11); (5, 10); (6, 9); (7, 8); (8, 7); (9, 6); (10, 5); (11, 4); (12, 3); (13, 2); (14, 1); (15, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 30; 32, 34) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 15); (1, 14); (2, 13); (3, 12); (4, 11); (5, 10); (6, 9); (7, 8); (8, 7); (9, 6); (10, 5); (11, 4); (12, 3); (13, 2); (14, 1); (15, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 30; 32, 36) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 15); (1, 14); (2, 13); (3, 12); (4, 11); (5, 10); (6, 9); (7, 8); (8, 7); (9, 6); (10, 5); (11, 4); (12, 3); (13, 2); (14, 1); (15, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 30; 32, 38) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 15); (1, 14); (2, 13); (3, 12); (4, 11); (5, 10); (6, 9); (7, 8); (8, 7); (9, 6); (10, 5); (11, 4); (12, 3); (13, 2); (14, 1); (15, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 32; 32, 34) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 16); (1, 15); (2, 14); (3, 13); (4, 12); (5, 11); (6, 10); (7, 9); (8, 8); (9, 7); (10, 6); (11, 5); (12, 4); (13, 3); (14, 2); (15, 1); (16, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 32; 34, 32) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 16); (1, 15); (2, 14); (3, 13); (4, 12); (5, 11); (6, 10); (7, 9); (8, 8); (9, 7); (10, 6); (11, 5); (12, 4); (13, 3); (14, 2); (15, 1); (16, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (17; 32; 34, 34) | 136 | 1 | g = 4, e = 16 | 1 | no | (0, 16); (1, 15); (2, 14); (3, 13); (4, 12); (5, 11); (6, 10); (7, 9); (8, 8); (9, 7); (10, 6); (11, 5); (12, 4); (13, 3); (14, 2); (15, 1); (16, 0) | 13968/17 ≈ 10^2.91 | 111744 |
| (5; 32; 18, 18) | 160 | 1 | g = 2, e = 4 | 8 | no | (2,) (forced: 𝔞 = (√5)) | 6273/32 ≈ 10^2.29 | 31365 |
| (17; 20; 20, 56) | 204 | 1 | g = 2, e = 16 | 2 | no | (5,) | 3860/51 ≈ 10^1.88 | 15440 |
| (17; 20; 20, 58) | 204 | 1 | g = 2, e = 16 | 2 | no | (5,) | 3860/51 ≈ 10^1.88 | 15440 |
| (17; 24; 24, 46) | 204 | 1 | g = 2, e = 16 | 2 | no | (6,) | 3860/51 ≈ 10^1.88 | 15440 |
| (17; 24; 24, 48) | 204 | 1 | g = 2, e = 16 | 2 | no | (6,) | 3860/51 ≈ 10^1.88 | 15440 |
| (17; 28; 28, 40) | 204 | 1 | g = 2, e = 16 | 2 | no | (7,) | 3860/51 ≈ 10^1.88 | 15440 |
| (17; 32; 32, 34) | 204 | 1 | g = 2, e = 16 | 2 | no | (8,) (forced: 𝔞 = (√17)) | 3860/51 ≈ 10^1.88 | 15440 |
| (17; 32; 34, 32) | 204 | 1 | g = 2, e = 16 | 2 | no | (8,) (forced: 𝔞 = (√17)) | 3860/51 ≈ 10^1.88 | 15440 |
| (17; 32; 34, 34) | 204 | 1 | g = 2, e = 16 | 2 | no | (8,) (forced: 𝔞 = (√17)) | 3860/51 ≈ 10^1.88 | 15440 |
| (5; 32; 18, 18) | 240 | 1 | g = 4, e = 4 | 4 | no | (0, 4); (1, 3); (2, 2); (3, 1); (4, 0) | 80/3 ≈ 10^1.43 | 6400 |

## 6. The extremal 5-modular target (5; 32; 18, 18)

Unique theta series; gcd of all coefficients a_j, b_j (j ≥ 1) = 16320 = [2, 6; 3, 1; 5, 1; 17, 1], so T0 (fixed-point-free σ of odd prime order q) can pass only for q ∈ {3, 5, 17}, and an element of order m with characteristic polynomial a power of Φ_m needs lcm(2, m) | 16320.

Surviving prime orders: 2, 3, 5, 7, 11, 17.  Types with q ≥ 7: 7-(10,4)-4; 11-(6,4)-4; 17-(4,0)-0.  Fixed-point-free types: 2-(64,0)-0, 3-(32,0)-0, 5-(16,0)-0, 17-(4,0)-0.

Excluded q ≥ 7, by n_q (reason): q = 7: 1: Hermite [F, L*∩QF], 2: Hermite [F, L*∩QF, Z], 3: Hermite [F, L*∩QF], 4: Hermite [F, L*∩QF], 5: Hermite [F, L*∩QF], 6: Hermite [F, L*∩QF], 7: Hermite [F, L*∩QF], 8: Hermite [F, L*∩QF], 9: Hermite [F, L*∩QF]; q = 11: 1: Hermite [F, L*∩QF], 2: Hermite [F, L*∩QF], 3: Hermite [F, L*∩QF], 4: Hermite [F, L*∩QF], 5: Hermite [F, L*∩QF]; q = 13: 1: Hermite [F, L*∩QF], 2: Hermite [F, L*∩QF], 3: Hermite [F, L*∩QF], 4: Hermite [F, L*∩QF], 5: Hermite [F, L*∩QF]; q = 17: 1: Hermite [F, L*∩QF], 2: Hermite [F, L*∩QF], 3: Hermite [F, L*∩QF]; q = 19: 1: Hermite [F, L*∩QF], 2: Hermite [F], 3: structure (B,C); q = 23: 1: Hermite [F, L*∩QF], 2: Hermite [F]; q = 29: 1: Hermite [F, L*∩QF], 2: Hermite [F]; q = 31: 1: Hermite [F, L*∩QF], 2: Hermite [F]; q = 37: 1: structure (B,C); q = 41: 1: Hermite [F]; q = 43: 1: structure (B,C); q = 47: 1: structure (B,C); q = 53: 1: structure (B,C); q = 59: 1: structure (B,C); q = 61: 1: Hermite [F].

Hermitian structures of rank ≤ 2 for this target: m = 51 (rank 2, unramified); m = 64 (rank 2, unramified); m = 68 (rank 2, unramified); m = 80 (rank 2, 5 ramified); m = 85 (rank 1, 5 ramified); m = 96 (rank 2, unramified); m = 120 (rank 2, 5 ramified); m = 136 (rank 1, unramified); m = 160 (rank 1, 5 ramified); m = 192 (rank 1, unramified); m = 204 (rank 1, unramified); m = 240 (rank 1, 5 ramified).

| m | rank | 5 in ℚ(ζ_m) | genera (patterns) | mass of each genus | status |
|---|---|---|---|---|---|
| 51 | 2 | unramified | 1: (1,) | 10^17.75 | not enumerable |
| 64 | 2 | unramified | 1: (1,) | 10^21.17 | not enumerable (base mass; local factor at 2 not computed) |
| 68 | 2 | unramified | 1: (1,) | 10^19.63 | not enumerable |
| 80 | 2 | ramified | √5-modular genus (other local types not computed) | 53205605495/1536 ≈ 10^7.54 | not enumerable |
| 85 | 1 | ramified (e = 4, f = 16, g = 1) | 1 (𝔞 = (√5) forced) | 73/2 ≈ 36 | 6205 Hermitian classes per genus (= h⁻(85)) if non-empty |
| 96 | 2 | unramified | 3: (0, 2); (1, 1); (2, 0) | 10^8.18, 10^19.36, 10^8.18 | not enumerable |
| 120 | 2 | ramified | √5-modular genus (other local types not computed) | 551327 ≈ 10^5.74 | not enumerable |
| 128 | 1 | – | – | – | excluded: T0 (lcm(2, m) ∤ 16320) |
| 136 | 1 | unramified | 2: (0, 1); (1, 0) | 10^2.91, 10^2.91 | mass < 10^5 |
| 160 | 1 | ramified (e = 4, f = 8, g = 2) | 1 (𝔞 = (√5) forced) | 6273/32 ≈ 196 | 31365 Hermitian classes per genus (= h⁻(160)) if non-empty |
| 192 | 1 | unramified | 2: (0, 1); (1, 0) | 10^2.50, 10^2.50 | mass < 10^5 |
| 204 | 1 | unramified | 2: (0, 1); (1, 0) | 10^1.88, 10^1.88 | mass < 10^5 |
| 240 | 1 | ramified (e = 4, f = 4, g = 4) | 5 (c = [[0, 4], [1, 3], [2, 2], [3, 1], [4, 0]]) | 80/3 ≈ 27 | 6400 Hermitian classes per genus (= h⁻(240)) if non-empty |

## 7. Number of Hermitian classes in a rank-1 genus (the factor 2 on ℚ(ζ₅₅))

K = ℚ(ζ_m) (m not a prime power), K⁺ its real subfield of degree d, h = h⁺h⁻, U = O_K^×, U⁺ = O_(K⁺)^×, U⁺_(≫0) its totally
positive units, Q = [U : μ_K U⁺] = 2 (Hasse unit index; Washington Cor. 4.13), h⁺_nar the narrow class number of K⁺.
A unimodular rank-1 Hermitian lattice is (J, a x ȳ) with a ∈ K⁺ totally positive and J J̄ a = 𝔇⁻¹ (𝔇 = 𝔇_(K⁺)O_K, as K/K⁺ is
unramified at all finite primes); (J, a) ≅ (λJ, a/N(λ)), λ ∈ K^×.  Since K/K⁺ is unramified at all finite primes, all such lattices
lie in one genus (locally there is one unimodular rank-1 Hermitian lattice at every finite place), and the unitary group of each is μ_K.

**Proposition.** The genus is empty or has exactly 2h⁻/Q = h⁻ classes, i.e. mass·|μ_K| = h⁻/|μ_K|·|μ_K|: the mass formula is right.

*Proof.* Classes ↔ pairs ([J], a mod N(U)) with J ∈ Cl(K) such that N_(K/K⁺)(J)𝔇_(K⁺) is narrowly principal and a running over a
coset of U⁺_(≫0) modulo the norms N(U) of the stabiliser U of J.  (i) By class field theory, N(Cl(K)) ⊆ Cl⁺_nar(K⁺) has index
[K ∩ H⁺_nar : K⁺] = 2 (K ⊆ H⁺_nar since K/K⁺ is unramified at all finite primes), so the number of admissible [J] is 0 or
|ker N| = h/(h⁺_nar/2) = 2h⁻h⁺/h⁺_nar.  (ii) h⁺_nar = h⁺·[U⁺_(≫0) : U⁺²].  (iii) N(U) ⊇ U⁺² with [N(U) : U⁺²] = Q
(N(ζu) = u²; and if Q = 2, N(ε) ∉ U⁺² for ε ∉ μU⁺, since N(ε) = u² gives ε/u ∈ μ).  So the a give [U⁺_(≫0) : U⁺²]/Q choices and
the number of classes is 2h⁻h⁺/h⁺_nar · h⁺_nar/(h⁺Q) = 2h⁻/Q.  ∎

**ℚ(ζ₅₅) (computed, results/r64_z55_count.json, `scripts/r64_z55_count.py 55 165`).** h⁻ = 10, h⁺ = 1, h⁺_nar = 4, so
[U⁺_(≫0) : U⁺²] = 4, Q = 2 (N(1 − ζ₅₅) = 2 − ζ − ζ⁻¹ is not a square in K⁺): 2h/h⁺_nar = 5 classes [J] carry a form, with
[U⁺_(≫0) : N(U)] = 2 forms each: **10 = h⁻(55) Hermitian classes**, as the mass formula says.  The direct enumeration reported 4 a₀
per class, which is [U⁺_(≫0) : U⁺²], not [U⁺_(≫0) : N(U)]: it counts a₀ modulo squares only, so every class appears twice, (J, a₀)
and (J, a₀·N(ε)), isometric via x ↦ εx for the unit ε = 1 − ζ (εJ = J).  5·4 = 20 is exactly the number found.  The missing factor
is therefore not a class-group or unit-index factor of the genus: the mass formula is right and the enumeration is a 2-to-1 cover.
(Likely cause, not checked: in the quotient by N(ε) the scripts r80_z165_enum2.py / r64_ideal_enum.py give the exponent of −1 in
the expression of N(ε) through the real units the value 0, so the sign class of N(ε) can be wrong and the quotient is skipped.)
m = 165 (PLAN 8.36): the same numbers (h⁺_nar = 4, Q = 2, 2 forms per class, 92620 = h⁻ classes); the '4 forms per class' there
are again modulo squares, so the 3056 lattices contain each Hermitian class twice — completeness (a superset) is unaffected.

**Non-emptiness (proof).**  By (i), the genus is non-empty iff the class of 𝔇_(K⁺) lies in N(Cl(K)) ⊆ Cl⁺_nar(K⁺), i.e. iff its
Artin symbol in Gal(K/K⁺) is trivial (the kernel of the Artin map Cl⁺_nar(K⁺) → Gal(K/K⁺) is N(Cl(K)), K/K⁺ being unramified at all
finite primes).  The Artin symbol of a prime 𝔮 of K⁺ is trivial iff 𝔮 splits in K.  The primes of 𝔇_(K⁺) lie over the l | m; since
𝔇_K = 𝔇_(K⁺)O_K, v_𝔮(𝔇_(K⁺)) = v_𝔏(𝔇_K) = a·φ(l^a) − l^(a−1) (the different exponent of ℚ(ζ_(l^a)), l^a ∥ m), and the primes over l
are inert in K/K⁺ iff they are fixed by conjugation, i.e. iff −1 ∈ ⟨l⟩ ⊆ (ℤ/m_l)^×, m_l = m/l^a.  **So the genus is non-empty iff
Σ g_l·(a·φ(l^a) − l^(a−1)) over those l is even** (g_l = number of primes over l).  No class group is needed.

| m | l: (a, g_l, v_l, primes over l inert in K/K⁺?) | sum | rank-1 unimodular genus |
|---|---|---|---|
| 55 | 5: (1, 2, 3, no); 11: (1, 4, 9, no) | 0 | non-empty |
| 165 | 3: (1, 2, 1, no); 5: (1, 2, 3, no); 11: (1, 4, 9, no) | 0 | non-empty |
| 85 | 5: (1, 1, 3, yes); 17: (1, 1, 15, yes) | 18 | non-empty |
| 136 | 2: (3, 2, 8, yes); 17: (1, 4, 15, no) | 16 | non-empty |
| 160 | 2: (5, 1, 64, yes); 5: (1, 2, 3, no) | 64 | non-empty |
| 192 | 2: (6, 1, 160, yes); 3: (1, 2, 1, no) | 160 | non-empty |
| 204 | 2: (2, 4, 2, no); 3: (1, 2, 1, no); 17: (1, 2, 15, no) | 0 | non-empty |
| 240 | 2: (4, 2, 24, no); 3: (1, 8, 1, no); 5: (1, 4, 3, no) | 0 | non-empty |

Checks (asserted): m = 55 and m = 165, where unimodular ideal lattices were found by enumeration, and m = 15, 20, 24, 60 (E8 has automorphisms with characteristic polynomial Φ15, Φ20, Φ24; E8 ⊗ ℤ[i] = E8 ⊥ E8 one with Φ60) come out non-empty; all 127 non-prime-power m < 1000 with φ(m) ≡ 4 mod 8 (no even unimodular lattice of that rank exists) come out empty.  Observation (computed, not used): for every non-prime-power m < 1000 with m ≢ 2 mod 4 the criterion is equivalent to 8 | φ(m): yes.
Hence every rank-1 genus with 𝔞 = 𝔠𝔠̄ (L ↦ 𝔠⁻¹L) over these fields is non-empty, with exactly h⁻(m) Hermitian classes.

Numerical check (results/r64_z55_count.json): m = 55: h⁻ = 10, h⁺ = 1, h⁺_nar = 4 = h⁺·[U⁺_(≫0) : U⁺²] with [U⁺_(≫0) : U⁺²] = 4, Q = 2 (N(1 − ζ) is not a square in K⁺); classes [J] with a form 2h/h⁺_nar = 5, forms per class [U⁺_(≫0) : N(U)] = 2 (modulo U⁺² instead: 4), Hermitian classes = 10 = 2h⁻/Q (counting a₀ modulo U⁺² would give 20). m = 165: h⁻ = 92620, h⁺ = 1, h⁺_nar = 4 = h⁺·[U⁺_(≫0) : U⁺²] with [U⁺_(≫0) : U⁺²] = 4, Q = 2 (N(1 − ζ) is not a square in K⁺); classes [J] with a form 2h/h⁺_nar = 46310, forms per class [U⁺_(≫0) : N(U)] = 2 (modulo U⁺² instead: 4), Hermitian classes = 92620 = 2h⁻/Q (counting a₀ modulo U⁺² would give 185240).

## Summary

* 75 targets (p = 5: 1, p = 11: 6, p = 13: 11, p = 17: 25, p = 19: 13, p = 23: 19; k ≤ 32).
* **Primes q ≥ 11 that can divide |Aut L| for some target: 11, 13, 17.  Every other prime 11 ≤ q ≤ 61 is impossible for every target (proof).**
* q = 7: 7-(9,10): 44 targets ((11; 28; 22, 32), (11; 30; 24, 30), (13; 23; 20, 42), (13; 25; 22, 38), (13; 26; 22, 38), (13; 27; 24, 36), (13; 29; 26, 32), (13; 29; 26, 34)) …; 7-(10,4): 17 targets ((5; 32; 18, 18), (11; 32; 26, 28), (11; 32; 28, 26), (11; 32; 28, 28), (13; 30; 26, 32), (13; 32; 28, 30), (13; 32; 30, 28), (13; 32; 30, 30)) ….
* q = 11: 11-(6,4): 39 targets ((5; 32; 18, 18), (11; 24; 20, 36), (11; 28; 22, 32), (11; 30; 24, 30), (11; 32; 26, 28), (11; 32; 28, 26), (11; 32; 28, 28), (13; 31; 28, 30)) ….
* q = 13: 13-(5,4): 17 targets ((13; 23; 20, 42), (13; 25; 22, 38), (13; 26; 22, 38), (13; 27; 24, 36), (13; 29; 26, 32), (13; 29; 26, 34), (13; 30; 26, 32), (13; 31; 28, 30)) ….
* q = 17: 17-(4,0): 30 targets ((5; 32; 18, 18), (11; 32; 26, 28), (11; 32; 28, 26), (11; 32; 28, 28), (13; 32; 28, 30), (13; 32; 30, 28), (13; 32; 30, 30), (17; 18; 18, 62)) ….
* (5; 32; 18, 18): prime orders 2, 3, 5, 7, 11, 17; types with q ≥ 7: 7-(10,4)-4, 11-(6,4)-4, 17-(4,0)-0.

## Genera of Hermitian rank ≤ 2 with mass < 10^5

One genus per pattern 𝔞 (L^#/L ≅ O/𝔞).  Rank 1: the mass is h⁻(m)/|μ_K| for every pattern, and mass·|μ_K| = h⁻(m) is the exact number of Hermitian classes of a non-empty genus (section 7); for 𝔞 = 𝔠𝔠̄ (every pattern at conjugate pairs; at primes fixed by conjugation even exponents) the genus is in bijection with the even unimodular genus (L ↦ 𝔠⁻¹L), which is non-empty for every m listed here except possibly 128 (section 7, proof).  For p ramified only the 𝔠𝔠̄ patterns are listed (others: mass not computed).  Galois conjugation permutes the patterns (and maps a genus onto a genus of ℤ-isometric lattices): 'orbits' = number of patterns up to Gal(ℚ(ζ_m)/ℚ).  'base' = m a power of 2 (local factor at 2 not included).  No rank-2 genus of any target has mass < 10^5 (rank-2 rows would be marked).

| m | rank | mass | ≈ | Hermitian classes per genus | targets: number of patterns (Galois orbits) [p ramified: *] |
|---|---|---|---|---|---|
| 85 | 1 | 73/2 | 36.5 | 6205 | 18 targets: **(5; 32; 18, 18)***: 1 (1); (11; 32; 26, 28): 2 (1); (11; 32; 28, 26): 2 (1); (11; 32; 28, 28): 2 (1); (13; 32; 28, 30): 12870 (810); (13; 32; 30, 28): 12870 (810); (13; 32; 30, 30): 12870 (810); (17; 24; 24, 46)*: 1 (1); (17; 24; 24, 48)*: 1 (1); (17; 32; 32, 34)*: 1 (1); (17; 32; 34, 32)*: 1 (1); (17; 32; 34, 34)*: 1 (1); (19; 32; 34, 36): 6 (3); (19; 32; 36, 34): 6 (3); (19; 32; 36, 36): 6 (3); (23; 32; 38, 40): 2 (1); (23; 32; 40, 38): 2 (1); (23; 32; 40, 40): 2 (1) |
| 128 | 1 | 359057/64 (base) | 5610 | 718114 | 6 targets: (17; 32; 32, 34): 6 (2); (17; 32; 34, 32): 6 (2); (17; 32; 34, 34): 6 (2); (23; 32; 38, 40): 2 (1); (23; 32; 40, 38): 2 (1); (23; 32; 40, 40): 2 (1) |
| 136 | 1 | 13968/17 | 821.6 | 111744 | 30 targets: **(5; 32; 18, 18)**: 2 (1); (11; 32; 26, 28): 2 (1); (11; 32; 28, 26): 2 (1); (11; 32; 28, 28): 2 (1); (13; 32; 28, 30): 70 (10); (13; 32; 30, 28): 70 (10); (13; 32; 30, 30): 70 (10); (17; 18; 18, 62)*: 10 (5); (17; 20; 20, 56)*: 11 (6); (17; 20; 20, 58)*: 11 (6); (17; 22; 22, 50)*: 12 (6); (17; 22; 22, 52)*: 12 (6); (17; 24; 24, 46)*: 13 (7); (17; 24; 24, 48)*: 13 (7); (17; 26; 26, 42)*: 14 (7); (17; 26; 26, 44)*: 14 (7); (17; 28; 28, 40)*: 15 (8); (17; 30; 30, 38)*: 16 (8); (17; 30; 32, 34)*: 16 (8); (17; 30; 32, 36)*: 16 (8); (17; 30; 32, 38)*: 16 (8); (17; 32; 32, 34)*: 17 (9); (17; 32; 34, 32)*: 17 (9); (17; 32; 34, 34)*: 17 (9); (19; 32; 34, 36): 6 (2); (19; 32; 36, 34): 6 (2); (19; 32; 36, 36): 6 (2); (23; 32; 38, 40): 2 (1); (23; 32; 40, 38): 2 (1); (23; 32; 40, 40): 2 (1) |
| 160 | 1 | 6273/32 | 196 | 31365 | 20 targets: **(5; 32; 18, 18)***: 1 (1); (11; 32; 26, 28): 6 (2); (11; 32; 28, 26): 6 (2); (11; 32; 28, 28): 6 (2); (13; 32; 28, 30): 6 (2); (13; 32; 30, 28): 6 (2); (13; 32; 30, 30): 6 (2); (17; 24; 24, 46): 56 (7); (17; 24; 24, 48): 56 (7); (17; 32; 32, 34): 70 (10); (17; 32; 34, 32): 70 (10); (17; 32; 34, 34): 70 (10); (19; 32; 34, 36): 6 (2); (19; 32; 36, 34): 6 (2); (19; 32; 36, 36): 6 (2); (23; 24; 26, 58): 56 (7); (23; 24; 26, 60): 56 (7); (23; 32; 38, 40): 70 (10); (23; 32; 40, 38): 70 (10); (23; 32; 40, 40): 70 (10) |
| 192 | 1 | 20451/64 | 319.5 | 61353 | 18 targets: **(5; 32; 18, 18)**: 2 (1); (11; 32; 26, 28): 2 (1); (11; 32; 28, 26): 2 (1); (11; 32; 28, 28): 2 (1); (13; 32; 28, 30): 2 (1); (13; 32; 30, 28): 2 (1); (13; 32; 30, 30): 2 (1); (17; 24; 24, 46): 56 (7); (17; 24; 24, 48): 56 (7); (17; 32; 32, 34): 70 (10); (17; 32; 34, 32): 70 (10); (17; 32; 34, 34): 70 (10); (19; 32; 34, 36): 2 (1); (19; 32; 36, 34): 2 (1); (19; 32; 36, 36): 2 (1); (23; 32; 38, 40): 6 (3); (23; 32; 40, 38): 6 (3); (23; 32; 40, 40): 6 (3) |
| 204 | 1 | 3860/51 | 75.69 | 15440 | 21 targets: **(5; 32; 18, 18)**: 2 (1); (11; 32; 26, 28): 2 (1); (11; 32; 28, 26): 2 (1); (11; 32; 28, 28): 2 (1); (13; 32; 28, 30): 70 (12); (13; 32; 30, 28): 70 (12); (13; 32; 30, 30): 70 (12); (17; 20; 20, 56)*: 1 (1); (17; 20; 20, 58)*: 1 (1); (17; 24; 24, 46)*: 1 (1); (17; 24; 24, 48)*: 1 (1); (17; 28; 28, 40)*: 1 (1); (17; 32; 32, 34)*: 1 (1); (17; 32; 34, 32)*: 1 (1); (17; 32; 34, 34)*: 1 (1); (19; 32; 34, 36): 6 (2); (19; 32; 36, 34): 6 (2); (19; 32; 36, 36): 6 (2); (23; 32; 38, 40): 2 (1); (23; 32; 40, 38): 2 (1); (23; 32; 40, 40): 2 (1) |
| 240 | 1 | 80/3 | 26.67 | 6400 | 22 targets: **(5; 32; 18, 18)***: 5 (3); (11; 24; 20, 36): 56 (7); (11; 32; 26, 28): 70 (12); (11; 32; 28, 26): 70 (12); (11; 32; 28, 28): 70 (12); (13; 32; 28, 30): 70 (12); (13; 32; 30, 28): 70 (12); (13; 32; 30, 30): 70 (12); (17; 24; 24, 46): 56 (7); (17; 24; 24, 48): 56 (7); (17; 32; 32, 34): 70 (12); (17; 32; 34, 32): 70 (12); (17; 32; 34, 34): 70 (12); (19; 24; 24, 52): 56 (7); (19; 32; 34, 36): 70 (12); (19; 32; 36, 34): 70 (12); (19; 32; 36, 36): 70 (12); (23; 24; 26, 58): 56 (7); (23; 24; 26, 60): 56 (7); (23; 32; 38, 40): 70 (12); (23; 32; 40, 38): 70 (12); (23; 32; 40, 40): 70 (12) |

**For (5; 32; 18, 18): genera with mass < 10^5 exist exactly for m ∈ {85 (rank 1), 136 (rank 1), 160 (rank 1), 192 (rank 1), 204 (rank 1), 240 (rank 1)}, all of rank 1 (ideal lattices).**  Rank 2 for this target: unramified m = 51, 64, 68, 96 have masses ≥ 10^8.18 (all patterns computed; m = 64 base mass); for m = 80, 120 (5 ramified) the √5-modular genus has masses 10^7.54 and 10^5.74, and every other genus has larger mass, because the primes over 5 are split in K/K⁺ for both m (so the local unitary group there is GL₂ and every lattice stabiliser lies in a hyperspecial one; the √5-modular stabiliser is hyperspecial).
