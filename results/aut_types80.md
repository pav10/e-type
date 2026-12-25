# Types of automorphisms of prime order of the rank-80 prime-level targets

Generated entirely by `python3 scripts/r80_aut_types.py` (one process); do not edit by hand.  The tests are those of `scripts/aut_types.py` (imported unchanged), with Lemma D for odd f switched on as for rank 92.  Method: G. Nebe, *Automorphisms of extremal unimodular lattices in dimension 72* (arXiv:1409.8473), §3, adapted to p-elementary lattices; lemmas and proofs in results/aut_types72.md (A, B, C, E, H, T) and results/aut_types92.md (0, D for odd f, T0 for families, P); nothing in them depends on n except the remark m m'/p ≥ n (here 80).  **All exclusions are proofs**; surviving types are only not excluded. Estimates of numbers of lattices from masses are marked as such.

## Checks

* Lemmas on known lattices (asserted; Lemma D for odd f switched on):

  * Leech lattice (check): all 16 known types of elements of prime order survive every test.  gcd of the theta coefficients = 65520 = [2, 4; 3, 2; 5, 1; 7, 1; 13, 1]; its odd prime divisors are exactly the odd q with a fixed-point-free type passing A–E, H: [3, 5, 7, 13].
  * Γ72, extremal even unimodular of rank 72 (check): all 9 known types of elements of prime order survive every test.  gcd of the theta coefficients = 138181680 = [2, 4; 3, 3; 5, 1; 7, 1; 13, 1; 19, 1; 37, 1]; its odd prime divisors are exactly the odd q with a fixed-point-free type passing A–E, H: [3, 5, 7, 13, 19, 37].
  * Γ72 against Nebe, Theorem 3.4 (odd q): every type allowed there survives here.  Types surviving here that Nebe excludes by further arguments (enumeration of the genus of F, Lemma 2.3, bounds for modular lattices, ideal lattices for q = 71; none of these is implemented here): 3-(15,42)-15, 3-(16,40)-14, 3-(16,40)-16, 3-(17,38)-15, 3-(17,38)-17, 3-(24,24)-16, 3-(24,24)-18, 3-(24,24)-20, 3-(24,24)-22, 3-(25,22)-17, 3-(25,22)-19, 3-(25,22)-21, 3-(26,20)-16, 3-(26,20)-18, 3-(27,18)-15, 3-(27,18)-17, 3-(28,16)-16, 5-(15,12)-9, 5-(15,12)-11, 7-(9,18)-9, 7-(10,12)-8, 7-(10,12)-10, 7-(11,6)-5, 11-(6,12)-6, 17-(4,8)-4, 71-(1,2)-1.

* Masses (asserted): std_mass(ℤ[ζ₃], rank 2) × local factor at p against the enumerated genus of even quaternary lattices of determinant p² with pL* ⊆ L: p = 2 (inert): 1 class(es), mass 1/72; p = 5 (inert): 1 class(es), mass 1/18; p = 7 (split): 1 class(es), mass 0; p = 11 (inert): 3 class(es), mass 5/36.
  Also asserted: h⁻(41) = 121 = h(ℚ(ζ₄₁)) (Washington's table), mass(ℤ[ζ₁₃], 2) = 1/312 + 1/676, mass(ℤ[ζ₇], 4) = 1/35280 + 1/57624, mass(ℤ[ζ₅], 2) = 1/600, mass(ℤ[ζ₃], 4) = 1/155520 (complete genera, as in the rank-72 script).

* Theta families: for all 10 targets the number of free parameters, the kissing numbers (unique series) and the congruence classes of the kissing numbers (families) recomputed here agree with the stored target lists (asserted); for the 7 unique series the family test T0 agrees with the gcd test for every odd q ≤ 79 (asserted).

* Hermite tests are floating-point comparisons of logarithms; smallest margin of a failed inequality: 7.2e-06; 142 distinct comparisons are equalities up to rounding (ranks 8, 24), treated as allowed.

## 1. The rank-80 targets

p = 2, 3: no target (proved in results/theta_targets_map.md).  p = 5: 10 targets with k ≤ 40 (the rescaled duals (80 − k; m', m) have the same automorphism types, Lemma 0).  Levels 17, 19 (23): results/r80_theta_n80_p*.json, see results/r80_targets.md.  Required γ ≥ √80 = 8.9443; best known γ in rank 80: 8.0207 (Mordell–Weil, Shioda j = 0, p = 41: min 14, det 41^12).

Columns 'q = 5', 'q = 7': the n_q of the surviving types; 'q ≥ 11': all surviving types q-(n_q, n_1)-s; 'fpf': odd primes with a surviving fixed-point-free type (q − 1 | 80 forces q ∈ {3, 5, 11, 17, 41}).  q = 2, 3 survive with fixed points for every target.

| p | k | m | m' | free | γ(L) | γ(L*) | q = 5: n_q | q = 7: n_q | q ≥ 11: surviving types | fpf |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 40 | 20 | 20 | 1 | 8.9443 | 8.9443 | 10,12–18,20 | 10–12 | 11-(8,0)-0; 13-(6,8)-6; 41-(2,0)-0 | 3, 5, 11, 41 |
| 5 | 39 | 20 | 20 | 0 | 9.1260 | 8.7661 | 13–17 | 11–12 | 13-(6,8)-6 | – |
| 5 | 28 | 16 | 26 | 0 | 9.1092 | 9.1336 | 10,13–17,20 | 11–12 | 13-(6,8)-6 | 3, 5 |
| 5 | 38 | 20 | 20 | 1 | 9.3115 | 8.5915 | 12–18,20 | 11–12 | 13-(6,8)-6 | 5 |
| 5 | 38 | 20 | 22 | 0 | 9.3115 | 9.4507 | 14–18,20 | 11–12 | 13-(6,8)-6 | 5 |
| 5 | 32 | 18 | 24 | 0 | 9.4555 | 9.1375 | 14–17,20 | 11–12 | 13-(6,8)-6 | 3, 5 |
| 5 | 34 | 18 | 24 | 0 | 9.0826 | 9.5127 | 14–17,20 | 11–12 | 11-(7,10)-7; 13-(6,8)-6 | 5 |
| 5 | 36 | 20 | 20 | 1 | 9.6938 | 8.2527 | 12–18,20 | 11–12 | 11-(7,10)-7; 13-(6,8)-6 | 3, 5 |
| 5 | 36 | 20 | 22 | 0 | 9.6938 | 9.0780 | 14–18,20 | 11 | 11-(7,10)-7; 13-(6,8)-6 | 3, 5 |
| 5 | 40 | 22 | 22 | 0 | 9.8387 | 9.8387 | 14–18,20 | 12 | 11-(8,0)-0; 13-(6,8)-6; 41-(2,0)-0 | 3, 5, 11, 41 |

## 2. Targets with a unique theta series

| target | a_(m/2), a_(m/2+1) | b_(m'/2), b_(m'/2+1) | gcd of all a_j, b_j (j ≥ 1) |
|---|---|---|---|
| (5; 28; 16, 26) | 141971886000, 10527134688000 | 146452320000, 1065497040000 | 600 = [2, 3; 3, 1; 5, 2] |
| (5; 32; 18, 24) | 683875920000, 21685306219200 | 84350304000, 3451421808000 | 2400 = [2, 5; 3, 1; 5, 2] |
| (5; 34; 18, 24) | 109682692000, 5515183057200 | 1027359429000, 658741308000 | 100 = [2, 2; 5, 2] |
| (5; 36; 20, 22) | 2043984559200, 23927116200000 | 25779768000, 4865892942000 | 600 = [2, 3; 3, 1; 5, 2] |
| (5; 38; 20, 22) | 340664093200, 7395897340000 | 703092068000, 5412502867000 | 100 = [2, 2; 5, 2] |
| (5; 39; 20, 20) | 152934633556, 3202454448800 | 21221075756, 901818200000 | 2 = ([2, 1]) |
| (5; 40; 22, 22) | 4089653568000, 8145552492000 | 4089653568000, 8145552492000 | 541200 = [2, 4; 3, 1; 5, 2; 11, 1; 41, 1] |

## 3. Full tables for a shortlist

The cheapest target of each level, all targets with a unique theta series, and the 5-modular target (5; 40; 20, 20).  For q = 2, 3 only the surviving n_q are listed.

### (p; k; m, m') = (5; 40; 20, 20)

n = 80, p = 5, k = 40, min L ≥ 20, min L* ≥ 4; 1 free parameters (test T0 on the integral family; T1 not applied).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {28–52} (108 types (n_q, s); s, k_F not listed); and 2-(80,0)-0 | 1–7: Hermite [Z]<br>8–9: Hermite [L*∩QZ, Z]<br>10–27: Hermite [F, L*∩QF, L*∩QZ, Z]<br>53–72: Hermite [F, L*∩QF]<br>73–79: Hermite [F] |
| 3 | 2 | n_q ∈ {18–30,32} (41 types (n_q, s); s, k_F not listed); and 3-(40,0)-0 | 1–4: Hermite [Z]<br>5,7,9–10,13: Hermite [F, L*∩QF, Z]<br>6,8,11–12,14–17: Hermite [F, L*∩QF, L*∩QZ, Z]<br>31,33–37: Hermite [F, L*∩QF]<br>38–39: Hermite [F] |
| 5 | – | 5-(10,40)-10 [20]<br>5-(12,32)-12 [16]<br>5-(13,28)-13 [14]<br>5-(14,24)-12 [12]; 5-(14,24)-13 [11,13]; 5-(14,24)-14 [10,12,14]<br>5-(15,20)-13 [10]; 5-(15,20)-14 [9,11]; 5-(15,20)-15 [8,10,12]<br>5-(16,16)-12 [8]; 5-(16,16)-13 [7,9]; 5-(16,16)-14 [6,8,10]; 5-(16,16)-15 [5,7,9,11]; 5-(16,16)-16 [4,6,8,10,12]<br>5-(17,12)-11 [6]; 5-(17,12)-12 [5,7]<br>5-(18,8)-8 [4]<br>5-(20,0)-0 [0] | 1–2: Hermite [Z]<br>3–9: Hermite [F, L*∩QF, Z]<br>11,19: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(10,20)-10 [10]<br>7-(11,14)-11 [4,10]<br>7-(12,8)-8 [4] | 1: Hermite [Z]<br>2–4: Hermite [F, L*∩QF, Z]<br>5–9: Hermite [F, L*∩QF]<br>13: structure (B,C) |
| 11 | 5 | 11-(8,0)-0 [0] | 1: Hermite [Z]<br>2: Hermite [F, L*∩QF, Z]<br>3–7: Hermite [F, L*∩QF] |
| 13 | 4 | 13-(6,8)-6 [4] | 1: Hermite [F, L*∩QF, Z]<br>2–5: Hermite [F, L*∩QF] |
| 17 | 16 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: Hermite [F]<br>5: structure (B) |
| 19 | 9 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: Hermite [F] |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F]<br>3: structure (B,C) |
| 29 | 14 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 3 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 37 | 36 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 41 | 20 | 41-(2,0)-0 [0] | 1: Hermite [F, L*∩QF] |
| 43 | 42 | **none** | 1: structure (B,C) |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |
| 67 | 22 | **none** | 1: structure (B,C) |
| 71 | 5 | **none** | 1: Hermite [F] |
| 73 | 72 | **none** | 1: structure (B,C) |
| 79 | 39 | **none** | 1: structure (B,C) |

### (p; k; m, m') = (5; 28; 16, 26)

n = 80, p = 5, k = 28, min L ≥ 16, min L* ≥ 26/5; unique theta series (tests T0, T1).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {29–51} (97 types (n_q, s); s, k_F not listed); and 2-(80,0)-0 | 1–5: Hermite [Z]<br>6–7: Hermite [L*∩QZ, Z]<br>8–9: Hermite [F, L*∩QZ, Z]<br>10–28: Hermite [F, L*∩QF, L*∩QZ, Z]<br>52–74: Hermite [F, L*∩QF]<br>75–79: Hermite [F] |
| 3 | 2 | n_q ∈ {18–30} (35 types (n_q, s); s, k_F not listed); and 3-(40,0)-0 | 1–3: Hermite [Z]<br>4–5: Hermite [F, L*∩QZ, Z]<br>6,15–17: Hermite [F, L*∩QF, L*∩QZ, Z]<br>7–14: Hermite [F, L*∩QF, Z]<br>31–37: Hermite [F, L*∩QF]<br>38–39: Hermite [F] |
| 5 | – | 5-(10,40)-10 [14]<br>5-(13,28)-13 [10]<br>5-(14,24)-13 [9]; 5-(14,24)-14 [8,10]<br>5-(15,20)-12 [7]; 5-(15,20)-13 [6,8]; 5-(15,20)-14 [5,7,9]; 5-(15,20)-15 [4,6,8,10]<br>5-(16,16)-12 [6]; 5-(16,16)-13 [5,7]; 5-(16,16)-14 [4,6,8]; 5-(16,16)-15 [3,5,7,9]; 5-(16,16)-16 [2,4,6,8,10]<br>5-(17,12)-11 [4]; 5-(17,12)-12 [3,5]<br>5-(20,0)-0 [0] | 1: Hermite [Z]<br>2: Hermite [F, Z]<br>3–7: Hermite [F, L*∩QF, Z]<br>8–9,11–12,18–19: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(11,14)-11 [4]<br>7-(12,8)-8 [4] | 1: Hermite [Z]<br>2: Hermite [F, Z]<br>3: Hermite [F, L*∩QF, Z]<br>4–10: Hermite [F, L*∩QF]<br>13: structure (B,C) |
| 11 | 5 | **none** | 1: Hermite [F, Z]<br>2–7: Hermite [F, L*∩QF]<br>8: structure (C) |
| 13 | 4 | 13-(6,8)-6 [4] | 1: Hermite [F, L*∩QF, Z]<br>2–5: Hermite [F, L*∩QF] |
| 17 | 16 | **none** | 1–4: Hermite [F, L*∩QF]<br>5: structure (B) |
| 19 | 9 | **none** | 1–2: Hermite [F, L*∩QF]<br>3: Hermite [F]<br>4: structure (B,C) |
| 23 | 22 | **none** | 1–2: Hermite [F, L*∩QF]<br>3: Hermite [F] |
| 29 | 14 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 3 | **none** | 1–2: Hermite [F, L*∩QF] |
| 37 | 36 | **none** | 1: Hermite [L*∩QF]<br>2: structure (B,C) |
| 41 | 20 | **none** | 1: Hermite [F, L*∩QF]<br>2: structure (C) |
| 43 | 42 | **none** | 1: Hermite [L*∩QF] |
| 47 | 46 | **none** | 1: Hermite [L*∩QF] |
| 53 | 52 | **none** | 1: Hermite [L*∩QF] |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: structure (B,C) |
| 67 | 22 | **none** | 1: Hermite [F] |
| 71 | 5 | **none** | 1: Hermite [F] |
| 73 | 72 | **none** | 1: structure (B,C) |
| 79 | 39 | **none** | 1: structure (B,C) |

### (p; k; m, m') = (5; 32; 18, 24)

n = 80, p = 5, k = 32, min L ≥ 18, min L* ≥ 24/5; unique theta series (tests T0, T1).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {30–50} (82 types (n_q, s); s, k_F not listed); and 2-(80,0)-0 | 1–6: Hermite [Z]<br>7–9: Hermite [F, L*∩QZ, Z]<br>10–29: Hermite [F, L*∩QF, L*∩QZ, Z]<br>51–73: Hermite [F, L*∩QF]<br>74–79: Hermite [F] |
| 3 | 2 | n_q ∈ {19–30} (33 types (n_q, s); s, k_F not listed); and 3-(40,0)-0 | 1–3: Hermite [Z]<br>4: Hermite [F, Z]<br>5–16: Hermite [F, L*∩QF, Z]<br>17–18: Hermite [F, L*∩QF, L*∩QZ, Z]<br>31–37: Hermite [F, L*∩QF]<br>38–39: Hermite [F] |
| 5 | – | 5-(14,24)-14 [10]<br>5-(15,20)-13 [8]; 5-(15,20)-14 [7,9]; 5-(15,20)-15 [6,8,10]<br>5-(16,16)-12 [6]; 5-(16,16)-13 [5,7]; 5-(16,16)-14 [4,6,8]; 5-(16,16)-15 [3,5,7,9]; 5-(16,16)-16 [2,4,6,8,10]<br>5-(17,12)-10 [5]; 5-(17,12)-11 [4,6]; 5-(17,12)-12 [3,5,7]<br>5-(20,0)-0 [0] | 1: Hermite [Z]<br>2: Hermite [F, Z]<br>3–6: Hermite [F, L*∩QF, Z]<br>7–13,18–19: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(11,14)-11 [8]<br>7-(12,8)-8 [2] | 1: Hermite [Z]<br>2–3: Hermite [F, L*∩QF, Z]<br>4–10: Hermite [F, L*∩QF]<br>13: Hermite [F] |
| 11 | 5 | **none** | 1: Hermite [F, Z]<br>2–6: Hermite [F, L*∩QF]<br>7: Hermite [F]<br>8: structure (C) |
| 13 | 4 | 13-(6,8)-6 [4] | 1: Hermite [F, L*∩QF, Z]<br>2–5: Hermite [F, L*∩QF] |
| 17 | 16 | **none** | 1–4: Hermite [F, L*∩QF]<br>5: structure (B) |
| 19 | 9 | **none** | 1–2: Hermite [F, L*∩QF]<br>3: Hermite [F]<br>4: structure (B,C) |
| 23 | 22 | **none** | 1–2: Hermite [F, L*∩QF]<br>3: Hermite [F] |
| 29 | 14 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 3 | **none** | 1–2: Hermite [F, L*∩QF] |
| 37 | 36 | **none** | 1: Hermite [L*∩QF]<br>2: structure (B,C) |
| 41 | 20 | **none** | 1: Hermite [F, L*∩QF]<br>2: structure (C) |
| 43 | 42 | **none** | 1: Hermite [L*∩QF] |
| 47 | 46 | **none** | 1: Hermite [L*∩QF] |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |
| 67 | 22 | **none** | 1: Hermite [F] |
| 71 | 5 | **none** | 1: Hermite [F] |
| 73 | 72 | **none** | 1: structure (B,C) |
| 79 | 39 | **none** | 1: structure (B,C) |

### (p; k; m, m') = (5; 34; 18, 24)

n = 80, p = 5, k = 34, min L ≥ 18, min L* ≥ 24/5; unique theta series (tests T0, T1).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {30–50} (82 types (n_q, s); s, k_F not listed); and 2-(80,0)-0 | 1–6: Hermite [Z]<br>7: Hermite [L*∩QZ, Z]<br>8–29: Hermite [F, L*∩QF, L*∩QZ, Z]<br>51–73: Hermite [F, L*∩QF]<br>74–79: Hermite [F] |
| 3 | 2 | n_q ∈ {19–30} (32 types (n_q, s); s, k_F not listed) | 1–3: Hermite [Z]<br>4,6–14: Hermite [F, L*∩QF, Z]<br>5,15–18: Hermite [F, L*∩QF, L*∩QZ, Z]<br>31–37: Hermite [F, L*∩QF]<br>38–39: Hermite [F]<br>40: structure (D) |
| 5 | – | 5-(14,24)-14 [10]<br>5-(15,20)-13 [8]; 5-(15,20)-14 [7,9]; 5-(15,20)-15 [6,8,10]<br>5-(16,16)-12 [6]; 5-(16,16)-13 [5,7]; 5-(16,16)-14 [4,6,8]; 5-(16,16)-15 [3,5,7,9]; 5-(16,16)-16 [2,4,6,8,10]<br>5-(17,12)-10 [5]; 5-(17,12)-11 [4,6]; 5-(17,12)-12 [3,5,7]<br>5-(20,0)-0 [0] | 1: Hermite [Z]<br>2–6: Hermite [F, L*∩QF, Z]<br>7–13,18–19: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(11,14)-11 [4]<br>7-(12,8)-8 [4] | 1: Hermite [Z]<br>2: Hermite [F, L*∩QF, Z]<br>3–10: Hermite [F, L*∩QF]<br>13: structure (B,C) |
| 11 | 5 | 11-(7,10)-7 [4] | 1–6: Hermite [F, L*∩QF]<br>8: structure (C) |
| 13 | 4 | 13-(6,8)-6 [2] | 1: Hermite [F, L*∩QF, Z]<br>2–5: Hermite [F, L*∩QF] |
| 17 | 16 | **none** | 1–2: Hermite [F, L*∩QF]<br>3–4: Hermite [F]<br>5: structure (B) |
| 19 | 9 | **none** | 1–2: Hermite [F, L*∩QF]<br>3: Hermite [F]<br>4: structure (B,C) |
| 23 | 22 | **none** | 1–3: Hermite [F, L*∩QF] |
| 29 | 14 | **none** | 1–2: Hermite [F, L*∩QF] |
| 31 | 3 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 37 | 36 | **none** | 1: Hermite [L*∩QF]<br>2: structure (B,C) |
| 41 | 20 | **none** | 1: Hermite [F, L*∩QF]<br>2: structure (C) |
| 43 | 42 | **none** | 1: Hermite [L*∩QF] |
| 47 | 46 | **none** | 1: Hermite [L*∩QF] |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |
| 67 | 22 | **none** | 1: Hermite [F] |
| 71 | 5 | **none** | 1: Hermite [F] |
| 73 | 72 | **none** | 1: structure (B,C) |
| 79 | 39 | **none** | 1: structure (B,C) |

### (p; k; m, m') = (5; 36; 20, 22)

n = 80, p = 5, k = 36, min L ≥ 20, min L* ≥ 22/5; unique theta series (tests T0, T1).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {30–50} (77 types (n_q, s); s, k_F not listed); and 2-(80,0)-0 | 1–5: Hermite [Z]<br>6–7,9: Hermite [F, Z]<br>8: Hermite [F, L*∩QZ, Z]<br>10–19,21: Hermite [F, L*∩QF, Z]<br>20,22–29: Hermite [F, L*∩QF, L*∩QZ, Z]<br>51–72: Hermite [F, L*∩QF]<br>73–79: Hermite [F] |
| 3 | 2 | n_q ∈ {19–30} (29 types (n_q, s); s, k_F not listed); and 3-(40,0)-0 | 1–3: Hermite [Z]<br>4: Hermite [F, Z]<br>5–17: Hermite [F, L*∩QF, Z]<br>18: Hermite [F, L*∩QF, L*∩QZ, Z]<br>31–37: Hermite [F, L*∩QF]<br>38–39: Hermite [F] |
| 5 | – | 5-(14,24)-13 [11]; 5-(14,24)-14 [10,12]<br>5-(15,20)-13 [10]; 5-(15,20)-14 [9,11]; 5-(15,20)-15 [8,10,12]<br>5-(16,16)-12 [8]; 5-(16,16)-13 [7,9]; 5-(16,16)-14 [6,8,10]; 5-(16,16)-15 [5,7,9,11]; 5-(16,16)-16 [4,6,8,10,12]<br>5-(17,12)-11 [6]; 5-(17,12)-12 [5,7]<br>5-(18,8)-8 [4]<br>5-(20,0)-0 [0] | 1: Hermite [Z]<br>2: Hermite [F, Z]<br>3–6: Hermite [F, L*∩QF, Z]<br>7–13,19: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(11,14)-11 [6] | 1: Hermite [Z]<br>2–3: Hermite [F, L*∩QF, Z]<br>4–10,12: Hermite [F, L*∩QF]<br>13: Hermite [F] |
| 11 | 5 | 11-(7,10)-7 [6] | 1: Hermite [F, Z]<br>2–6: Hermite [F, L*∩QF]<br>8: structure (C) |
| 13 | 4 | 13-(6,8)-6 [4] | 1: Hermite [F, L*∩QF, Z]<br>2–5: Hermite [F, L*∩QF] |
| 17 | 16 | **none** | 1–2: Hermite [F, L*∩QF]<br>3–4: Hermite [F]<br>5: structure (B) |
| 19 | 9 | **none** | 1–2: Hermite [F, L*∩QF]<br>3–4: Hermite [F] |
| 23 | 22 | **none** | 1–3: Hermite [F, L*∩QF] |
| 29 | 14 | **none** | 1–2: Hermite [F, L*∩QF] |
| 31 | 3 | **none** | 1–2: Hermite [F, L*∩QF] |
| 37 | 36 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 41 | 20 | **none** | 1: Hermite [F, L*∩QF]<br>2: structure (C) |
| 43 | 42 | **none** | 1: Hermite [L*∩QF] |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |
| 67 | 22 | **none** | 1: Hermite [F] |
| 71 | 5 | **none** | 1: Hermite [F] |
| 73 | 72 | **none** | 1: structure (B,C) |
| 79 | 39 | **none** | 1: structure (B,C) |

### (p; k; m, m') = (5; 38; 20, 22)

n = 80, p = 5, k = 38, min L ≥ 20, min L* ≥ 22/5; unique theta series (tests T0, T1).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {30–50} (80 types (n_q, s); s, k_F not listed); and 2-(80,0)-0 | 1–7: Hermite [Z]<br>8–29: Hermite [F, L*∩QF, L*∩QZ, Z]<br>51–72: Hermite [F, L*∩QF]<br>73–79: Hermite [F] |
| 3 | 2 | n_q ∈ {19–30} (31 types (n_q, s); s, k_F not listed) | 1–3: Hermite [Z]<br>4–15: Hermite [F, L*∩QF, Z]<br>16–18: Hermite [F, L*∩QF, L*∩QZ, Z]<br>31–37: Hermite [F, L*∩QF]<br>38–39: Hermite [F]<br>40: structure (D) |
| 5 | – | 5-(14,24)-13 [11]; 5-(14,24)-14 [10,12]<br>5-(15,20)-13 [10]; 5-(15,20)-14 [9,11]; 5-(15,20)-15 [8,10,12]<br>5-(16,16)-12 [8]; 5-(16,16)-13 [7,9]; 5-(16,16)-14 [6,8,10]; 5-(16,16)-15 [5,7,9,11]; 5-(16,16)-16 [4,6,8,10,12]<br>5-(17,12)-11 [6]; 5-(17,12)-12 [5,7]<br>5-(18,8)-8 [4]<br>5-(20,0)-0 [0] | 1: Hermite [Z]<br>2–6: Hermite [F, L*∩QF, Z]<br>7–13,19: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(11,14)-11 [8]<br>7-(12,8)-8 [2] | 1: Hermite [Z]<br>2: Hermite [F, L*∩QF, Z]<br>3–10: Hermite [F, L*∩QF]<br>13: Hermite [F] |
| 11 | 5 | **none** | 1–7: Hermite [F, L*∩QF]<br>8: structure (C) |
| 13 | 4 | 13-(6,8)-6 [2] | 1: Hermite [F, L*∩QF, Z]<br>2–5: Hermite [F, L*∩QF] |
| 17 | 16 | **none** | 1–2: Hermite [F, L*∩QF]<br>3–4: Hermite [F]<br>5: structure (B) |
| 19 | 9 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: Hermite [F] |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F]<br>3: structure (B,C) |
| 29 | 14 | **none** | 1–2: Hermite [F, L*∩QF] |
| 31 | 3 | **none** | 1–2: Hermite [F, L*∩QF] |
| 37 | 36 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 41 | 20 | **none** | 1: Hermite [F, L*∩QF]<br>2: structure (C) |
| 43 | 42 | **none** | 1: Hermite [L*∩QF] |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |
| 67 | 22 | **none** | 1: structure (B,C) |
| 71 | 5 | **none** | 1: Hermite [F] |
| 73 | 72 | **none** | 1: structure (B,C) |
| 79 | 39 | **none** | 1: structure (B,C) |

### (p; k; m, m') = (5; 39; 20, 20)

n = 80, p = 5, k = 39, min L ≥ 20, min L* ≥ 4; unique theta series (tests T0, T1).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {28–52} (107 types (n_q, s); s, k_F not listed); and 2-(80,0)-0 | 1–7: Hermite [Z]<br>8: Hermite [L*∩QZ, Z]<br>9: Hermite [F, L*∩QZ, Z]<br>10–27: Hermite [F, L*∩QF, L*∩QZ, Z]<br>53–72: Hermite [F, L*∩QF]<br>73–79: Hermite [F] |
| 3 | 2 | n_q ∈ {18–31} (39 types (n_q, s); s, k_F not listed) | 1–4: Hermite [Z]<br>5: Hermite [F, Z]<br>6–14: Hermite [F, L*∩QF, Z]<br>15–17: Hermite [F, L*∩QF, L*∩QZ, Z]<br>32–36: Hermite [F, L*∩QF]<br>37–39: Hermite [F]<br>40: structure (C) |
| 5 | – | 5-(13,28)-12 [14]; 5-(13,28)-13 [13,15]<br>5-(14,24)-13 [12]; 5-(14,24)-14 [11,13]<br>5-(15,20)-12 [10]; 5-(15,20)-13 [9,11]; 5-(15,20)-14 [8,10,12]; 5-(15,20)-15 [7,9,11,13]<br>5-(16,16)-11 [8]; 5-(16,16)-12 [7,9]; 5-(16,16)-13 [6,8,10]; 5-(16,16)-14 [5,7,9,11]; 5-(16,16)-15 [4,6,8,10,12]; 5-(16,16)-16 [3,5,7,9,11,13]<br>5-(17,12)-10 [6]; 5-(17,12)-11 [5,7]; 5-(17,12)-12 [4,6,8] | 1–2: Hermite [Z]<br>3–8: Hermite [F, L*∩QF, Z]<br>9–12,18–19: Hermite [F, L*∩QF]<br>20: structure (B) |
| 7 | 6 | 7-(11,14)-11 [9]<br>7-(12,8)-8 [3] | 1: Hermite [Z]<br>2: Hermite [F, Z]<br>3–4: Hermite [F, L*∩QF, Z]<br>5–10: Hermite [F, L*∩QF]<br>13: structure (B,C) |
| 11 | 5 | **none** | 1: Hermite [F, Z]<br>2: Hermite [F, L*∩QF, Z]<br>3–7: Hermite [F, L*∩QF]<br>8: structure (C) |
| 13 | 4 | 13-(6,8)-6 [3] | 1: Hermite [F, L*∩QF, Z]<br>2–5: Hermite [F, L*∩QF] |
| 17 | 16 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: Hermite [F]<br>5: structure (B) |
| 19 | 9 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: Hermite [F] |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F]<br>3: structure (B,C) |
| 29 | 14 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 3 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 37 | 36 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 41 | 20 | **none** | 1: Hermite [F, L*∩QF]<br>2: structure (C) |
| 43 | 42 | **none** | 1: structure (B,C) |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |
| 67 | 22 | **none** | 1: structure (B,C) |
| 71 | 5 | **none** | 1: Hermite [F] |
| 73 | 72 | **none** | 1: structure (B,C) |
| 79 | 39 | **none** | 1: structure (B,C) |

### (p; k; m, m') = (5; 40; 22, 22)

n = 80, p = 5, k = 40, min L ≥ 22, min L* ≥ 22/5; unique theta series (tests T0, T1).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | n_q ∈ {32–48} (57 types (n_q, s); s, k_F not listed); and 2-(80,0)-0 | 1–5: Hermite [Z]<br>6–22,24: Hermite [F, L*∩QF, Z]<br>23,25–31: Hermite [F, L*∩QF, L*∩QZ, Z]<br>49–70: Hermite [F, L*∩QF]<br>71–79: Hermite [F] |
| 3 | 2 | n_q ∈ {20–30} (21 types (n_q, s); s, k_F not listed); and 3-(40,0)-0 | 1–2: Hermite [Z]<br>3–18: Hermite [F, L*∩QF, Z]<br>19: Hermite [F, L*∩QF, L*∩QZ, Z]<br>31–36: Hermite [F, L*∩QF]<br>37–39: Hermite [F] |
| 5 | – | 5-(14,24)-14 [12]<br>5-(15,20)-13 [10]; 5-(15,20)-14 [9,11]; 5-(15,20)-15 [8,10,12]<br>5-(16,16)-12 [8]; 5-(16,16)-13 [7,9]; 5-(16,16)-14 [6,8,10]; 5-(16,16)-15 [5,7,9,11]; 5-(16,16)-16 [4,6,8,10,12]<br>5-(17,12)-11 [6]; 5-(17,12)-12 [5,7]<br>5-(18,8)-8 [4]<br>5-(20,0)-0 [0] | 1: Hermite [Z]<br>2–4: Hermite [F, L*∩QF, Z]<br>5–13,19: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(12,8)-8 [4] | 1: Hermite [Z]<br>2: Hermite [F, L*∩QF, Z]<br>3–11: Hermite [F, L*∩QF]<br>13: structure (B,C) |
| 11 | 5 | 11-(8,0)-0 [0] | 1–7: Hermite [F, L*∩QF] |
| 13 | 4 | 13-(6,8)-6 [4] | 1–5: Hermite [F, L*∩QF] |
| 17 | 16 | **none** | 1–2: Hermite [F, L*∩QF]<br>3–4: Hermite [F]<br>5: structure (B) |
| 19 | 9 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: Hermite [F] |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F]<br>3: structure (B,C) |
| 29 | 14 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 3 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 37 | 36 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 41 | 20 | 41-(2,0)-0 [0] | 1: Hermite [F, L*∩QF] |
| 43 | 42 | **none** | 1: structure (B,C) |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |
| 67 | 22 | **none** | 1: structure (B,C) |
| 71 | 5 | **none** | 1: Hermite [F] |
| 73 | 72 | **none** | 1: structure (B,C) |
| 79 | 39 | **none** | 1: structure (B,C) |

## 4. Primes q ≥ 11

For each prime q ≥ 11 and each n_q: the targets admitting the type and the tests excluding it for the others (first failing test group).

| q | n_q | n_1 | targets admitting (s) | (p, k)×count | excluded by (number of targets) |
|---|---|---|---|---|---|
| 11 | 1 | 70 | **0** | – | Hermite: 10 |
| 11 | 2 | 60 | **0** | – | Hermite: 10 |
| 11 | 3 | 50 | **0** | – | Hermite: 10 |
| 11 | 4 | 40 | **0** | – | Hermite: 10 |
| 11 | 5 | 30 | **0** | – | Hermite: 10 |
| 11 | 6 | 20 | **0** | – | Hermite: 10 |
| 11 | 7 | 10 | 3 (s ∈ {7}) | (5, 34)×1, (5, 36)×2 | Hermite: 7 |
| 11 | 8 | 0 | 2 (s ∈ {0}) | (5, 40)×2 | structure (C): 8 |
| 13 | 1 | 68 | **0** | – | Hermite: 10 |
| 13 | 2 | 56 | **0** | – | Hermite: 10 |
| 13 | 3 | 44 | **0** | – | Hermite: 10 |
| 13 | 4 | 32 | **0** | – | Hermite: 10 |
| 13 | 5 | 20 | **0** | – | Hermite: 10 |
| 13 | 6 | 8 | 10 (s ∈ {6}) | (5, 28)×1, (5, 32)×1, (5, 34)×1, (5, 36)×2, (5, 38)×2, (5, 39)×1, (5, 40)×2 | – |
| 17 | 1 | 64 | **0** | – | Hermite: 10 |
| 17 | 2 | 48 | **0** | – | Hermite: 10 |
| 17 | 3 | 32 | **0** | – | Hermite: 10 |
| 17 | 4 | 16 | **0** | – | Hermite: 10 |
| 17 | 5 | 0 | **0** | – | structure (B): 10 |
| 19 | 1 | 62 | **0** | – | Hermite: 10 |
| 19 | 2 | 44 | **0** | – | Hermite: 10 |
| 19 | 3 | 26 | **0** | – | Hermite: 10 |
| 19 | 4 | 8 | **0** | – | Hermite: 7, structure (B,C): 3 |
| 23 | 1 | 58 | **0** | – | Hermite: 10 |
| 23 | 2 | 36 | **0** | – | Hermite: 10 |
| 23 | 3 | 14 | **0** | – | Hermite: 5, structure (B,C): 5 |
| 29 | 1 | 52 | **0** | – | Hermite: 10 |
| 29 | 2 | 24 | **0** | – | Hermite: 10 |
| 31 | 1 | 50 | **0** | – | Hermite: 10 |
| 31 | 2 | 20 | **0** | – | Hermite: 10 |
| 37 | 1 | 44 | **0** | – | Hermite: 10 |
| 37 | 2 | 8 | **0** | – | Hermite: 7, structure (B,C): 3 |
| 41 | 1 | 40 | **0** | – | Hermite: 10 |
| 41 | 2 | 0 | 2 (s ∈ {0}) | (5, 40)×2 | structure (C): 8 |
| 43 | 1 | 38 | **0** | – | Hermite: 7, structure (B,C): 3 |
| 47 | 1 | 34 | **0** | – | Hermite: 3, structure (B,C): 7 |
| 53 | 1 | 28 | **0** | – | Hermite: 1, structure (B,C): 9 |
| 59 | 1 | 22 | **0** | – | structure (B,C): 10 |
| 61 | 1 | 20 | **0** | – | Hermite: 9, structure (B,C): 1 |
| 67 | 1 | 14 | **0** | – | Hermite: 5, structure (B,C): 5 |
| 71 | 1 | 10 | **0** | – | Hermite: 10 |
| 73 | 1 | 8 | **0** | – | structure (B,C): 10 |
| 79 | 1 | 2 | **0** | – | structure (B,C): 10 |

**Primes q ≥ 11 surviving for some target:** 11, 13, 41.

**q = 41 (φ = 40).**  41-(1,40): none (Hermite: 10); 41-(2,0): 2 targets: (5; 40; 20, 20) s∈{0}, (5; 40; 22, 22) s∈{0}.

**q = 17 (φ = 16).**  17-(1,64): none (Hermite: 10); 17-(2,48): none (Hermite: 10); 17-(3,32): none (Hermite: 10); 17-(4,16): none (Hermite: 10); 17-(5,0): none (structure (B): 10).

**q = 11 (φ = 10).**  11-(1,70): none (Hermite: 10); 11-(2,60): none (Hermite: 10); 11-(3,50): none (Hermite: 10); 11-(4,40): none (Hermite: 10); 11-(5,30): none (Hermite: 10); 11-(6,20): none (Hermite: 10); 11-(7,10): 3 targets: (5; 34; 18, 24) s∈{7}, (5; 36; 20, 20) s∈{7}, (5; 36; 20, 22) s∈{7}; 11-(8,0): 2 targets: (5; 40; 20, 20) s∈{0}, (5; 40; 22, 22) s∈{0}.

## 5. Hermitian structures of rank ≤ 2 over cyclotomic fields

A target L is a Hermitian ℤ[ζ_m]-lattice of rank r = 80/φ(m) iff it has an automorphism σ of order m (or 2m, m odd) with minimal polynomial Φ_m.  Fields (conductor m): φ(m) = 40: 41, 55, 75, 88, 100, 132 (rank 2); φ(m) = 80: 123, 164, 165, 176, 200, 220, 264, 300 (rank 1, ideal lattices).  Necessary: (a) some integral theta series of the family is ≡ 0 mod lcm(2, m) (T0); (b) every odd prime q | m has a surviving fixed-point-free type q-(80/(q−1), 0)-0 (σ^(m/q) acts without fixed points); (c) for p ∤ m the pattern condition (Lemmas C, D, P) on L^#/L ≅ ⊕ (O/𝔭)^(a_𝔭) of order p^k.

| m | φ(m) | rank | std_mass(m, r) | pass T0 | + (b) | p ∤ m: pattern survivors (by level) | p ∣ m: survivors of (a), (b) (by level) | (5; 40; 20, 20)? |
|---|---|---|---|---|---|---|---|---|
| 41 | 40 | 2 | 10^14.51 | 2 | 2 | p = 5: 2 | – | unramified |
| 55 | 40 | 2 | 10^10.88 | 2 | 2 | – | p = 5: 2 | 5 ramified |
| 75 | 40 | 2 | 10^10.81 | 6 | 6 | – | p = 5: 6 | 5 ramified |
| 88 | 40 | 2 | 10^14.05 | 2 | 2 | p = 5: 2 | – | unramified |
| 100 | 40 | 2 | 10^13.56 | 9 | 9 | – | p = 5: 9 | 5 ramified |
| 123 | 80 | 1 | 10^4.53 | 2 | 2 | p = 5: 2 | – | unramified |
| 132 | 40 | 2 | 10^11.31 | 2 | 2 | p = 5: 2 | – | unramified |
| 164 | 80 | 1 | 10^5.70 | 2 | 2 | p = 5: 2 | – | unramified |
| 165 | 80 | 1 | 10^2.45 | 2 | 2 | – | p = 5: 2 | 5 ramified |
| 176 | 80 | 1 | 10^5.22 | 2 | 2 | p = 5: 2 | – | unramified |
| 200 | 80 | 1 | 10^4.87 | 6 | 6 | – | p = 5: 6 | 5 ramified |
| 220 | 80 | 1 | 10^3.59 | 2 | 2 | – | p = 5: 2 | 5 ramified |
| 264 | 80 | 1 | 10^3.85 | 2 | 2 | p = 5: 2 | – | unramified |
| 300 | 80 | 1 | 10^3.64 | 6 | 6 | – | p = 5: 6 | 5 ramified |

### Masses, p ∤ m

Mass of the genus (one genus per pattern (a_𝔭)) = standard mass × local factor at p (Gaussian binomials for split pairs, unitary analogues for primes inert over K⁺); the standard mass 2^(1 − r φ(m)/2) Π_(j ≤ r) |L_(K⁺)(1 − j, χ^j)| uses exact L-values (scripts/aut_types.py; checked on complete genera).  For m = q prime the genus is the one of symplectic type at 𝔓 (s = 0).  Number of classes ≥ mass·lcm(2, m) (Aut ⊇ μ_lcm(2,m)): an estimate, marked ≈.

Rows for (5; 40; 20, 20) and the cheapest target of each level only (all rows: results/r80_aut_types.json).

| target | m | rank | p in ℚ(ζ_m) | patterns | standard mass | mass (smallest pattern) | mass (all patterns) | classes ≳ |
|---|---|---|---|---|---|---|---|---|
| (5; 40; 20, 20) | 41 | 2 | f = 20, 2 inert over K⁺ (norm 5^10) | (0, 2); (1, 1); (2, 0) | 10^14.51 | 10^14.51 | 10^28.49 | 10^16.4 |
| (5; 40; 20, 20) | 88 | 2 | f = 10, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^14.05 | 10^14.05 | 10^28.03 | 10^16.0 |
| (5; 40; 20, 20) | 123 | 1 | f = 20, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^4.53 | 10^4.53 | 10^4.84 | 10^6.9 |
| (5; 40; 20, 20) | 132 | 2 | f = 10, 2 conjugate pair(s) | (0, 2); (1, 1); (2, 0) | 10^11.31 | 10^11.31 | 10^25.29 | 10^13.4 |
| (5; 40; 20, 20) | 164 | 1 | f = 20, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^5.70 | 10^5.70 | 10^6.00 | 10^7.9 |
| (5; 40; 20, 20) | 176 | 1 | f = 20, 2 conjugate pair(s) | (0, 1); (1, 0) | 10^5.22 | 10^5.22 | 10^5.52 | 10^7.5 |
| (5; 40; 20, 20) | 264 | 1 | f = 10, 4 conjugate pair(s) | (0, 0, 1, 1); (0, 1, 0, 1); (0, 1, 1, 0); (1, 0, 0, 1); (1, 0, 1, 0); (1, 1, 0, 0) | 10^3.85 | 10^3.85 | 10^4.63 | 10^6.3 |

### p ∣ m (p ramified in ℚ(ζ_m))

p = (𝔓₁⋯𝔓_g)^e in ℚ(ζ_m) (residue degree f).  K/K⁺ is unramified at every finite prime (m is not a prime power), so Lemma P applies with right-hand side 0 at the primes over p fixed by conjugation.  **Rank 1:** L^#/L ≅ O/𝔞 with 𝔞 = 𝔞̄ ∣ (p) (pL* ⊆ L), N𝔞 = p^k; 𝔞 = Π 𝔓_i^(c_i), 0 ≤ c_i ≤ e.  When 𝔞 = 𝔠𝔠̄ (always for conjugate pairs, and for fixed primes with even c_i) the map L ↦ 𝔠⁻¹L is a bijection onto the even unimodular ideal lattices (b even because K/K⁺ is unramified at 2), so the genus has mass std_mass(m, 1) and exactly std_mass(m, 1)·|μ_K| = (number of) Hermitian classes (the unitary group of a rank-1 lattice is μ_K).  For the 5-modular target (k = 40, p = 5) the pattern c_i = e/2 is 𝔞 = (√5) and L = (J, b_(βa₀)) with M = (J, b_(a₀)) even unimodular and β = 2 − ζ₅ − ζ₅⁻¹ totally positive (as at rank 72, results/aut_types72.md).  **Rank 2:** only the √5-modular genus (L^# = (√5)⁻¹L, equivalent to the unimodular genus by scaling with β) is evaluated; other local types at 𝔓 | 5 are not.

Rows for the p = 5 targets, (5; 40; 20, 20) and the cheapest target of each level (p ∣ m occurs only for p = 5, 11); all rows in results/r80_aut_types.json.

| target | m | rank | p = (𝔓₁…𝔓_g)^e | f | 𝔓 fixed by conj. | patterns (c_i) (rank 1) | mass of each genus | Hermitian classes per genus |
|---|---|---|---|---|---|---|---|---|
| (5; 40; 20, 20) | 55 | 2 | g = 2, e = 4 | 5 | no | – | √5-modular genus: 10^10.88; other local types not computed | – |
| (5; 40; 22, 22) | 55 | 2 | g = 2, e = 4 | 5 | no | – | √5-modular genus: 10^10.88; other local types not computed | – |
| (5; 28; 16, 26) | 75 | 2 | g = 1, e = 20 | 2 | yes | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 32; 18, 24) | 75 | 2 | g = 1, e = 20 | 2 | yes | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 36; 20, 20) | 75 | 2 | g = 1, e = 20 | 2 | yes | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 36; 20, 22) | 75 | 2 | g = 1, e = 20 | 2 | yes | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 40; 20, 20) | 75 | 2 | g = 1, e = 20 | 2 | yes | – | √5-modular genus: 10^10.81; other local types not computed | – |
| (5; 40; 22, 22) | 75 | 2 | g = 1, e = 20 | 2 | yes | – | √5-modular genus: 10^10.81; other local types not computed | – |
| (5; 28; 16, 26) | 100 | 2 | g = 2, e = 20 | 1 | no | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 32; 18, 24) | 100 | 2 | g = 2, e = 20 | 1 | no | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 34; 18, 24) | 100 | 2 | g = 2, e = 20 | 1 | no | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 36; 20, 20) | 100 | 2 | g = 2, e = 20 | 1 | no | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 36; 20, 22) | 100 | 2 | g = 2, e = 20 | 1 | no | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 38; 20, 20) | 100 | 2 | g = 2, e = 20 | 1 | no | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 38; 20, 22) | 100 | 2 | g = 2, e = 20 | 1 | no | – | √5-modular genus impossible (k ≠ 40); not computed | – |
| (5; 40; 20, 20) | 100 | 2 | g = 2, e = 20 | 1 | no | – | √5-modular genus: 10^13.56; other local types not computed | – |
| (5; 40; 22, 22) | 100 | 2 | g = 2, e = 20 | 1 | no | – | √5-modular genus: 10^13.56; other local types not computed | – |
| (5; 40; 20, 20) | 165 | 1 | g = 2, e = 4 | 10 | no | (2,) (forced: 𝔞 = (√5)) | 842/3 ≈ 10^2.45 | 92620 |
| (5; 40; 22, 22) | 165 | 1 | g = 2, e = 4 | 10 | no | (2,) (forced: 𝔞 = (√5)) | 842/3 ≈ 10^2.45 | 92620 |
| (5; 28; 16, 26) | 200 | 1 | g = 2, e = 20 | 2 | no | (7,) | 2981561/40 ≈ 10^4.87 | 14907805 |
| (5; 32; 18, 24) | 200 | 1 | g = 2, e = 20 | 2 | no | (8,) | 2981561/40 ≈ 10^4.87 | 14907805 |
| (5; 36; 20, 20) | 200 | 1 | g = 2, e = 20 | 2 | no | (9,) | 2981561/40 ≈ 10^4.87 | 14907805 |
| (5; 36; 20, 22) | 200 | 1 | g = 2, e = 20 | 2 | no | (9,) | 2981561/40 ≈ 10^4.87 | 14907805 |
| (5; 40; 20, 20) | 200 | 1 | g = 2, e = 20 | 2 | no | (10,) (forced: 𝔞 = (√5)) | 2981561/40 ≈ 10^4.87 | 14907805 |
| (5; 40; 22, 22) | 200 | 1 | g = 2, e = 20 | 2 | no | (10,) (forced: 𝔞 = (√5)) | 2981561/40 ≈ 10^4.87 | 14907805 |
| (5; 40; 20, 20) | 220 | 1 | g = 4, e = 4 | 5 | no | (0, 4); (1, 3); (2, 2); (3, 1); (4, 0) | 42811/11 ≈ 10^3.59 | 856220 |
| (5; 40; 22, 22) | 220 | 1 | g = 4, e = 4 | 5 | no | (0, 4); (1, 3); (2, 2); (3, 1); (4, 0) | 42811/11 ≈ 10^3.59 | 856220 |
| (5; 28; 16, 26) | 300 | 1 | g = 2, e = 20 | 2 | no | (7,) | 261481/60 ≈ 10^3.64 | 1307405 |
| (5; 32; 18, 24) | 300 | 1 | g = 2, e = 20 | 2 | no | (8,) | 261481/60 ≈ 10^3.64 | 1307405 |
| (5; 36; 20, 20) | 300 | 1 | g = 2, e = 20 | 2 | no | (9,) | 261481/60 ≈ 10^3.64 | 1307405 |
| (5; 36; 20, 22) | 300 | 1 | g = 2, e = 20 | 2 | no | (9,) | 261481/60 ≈ 10^3.64 | 1307405 |
| (5; 40; 20, 20) | 300 | 1 | g = 2, e = 20 | 2 | no | (10,) (forced: 𝔞 = (√5)) | 261481/60 ≈ 10^3.64 | 1307405 |
| (5; 40; 22, 22) | 300 | 1 | g = 2, e = 20 | 2 | no | (10,) (forced: 𝔞 = (√5)) | 261481/60 ≈ 10^3.64 | 1307405 |

**Principal classes (J = O) of the 5-modular ideal lattices** (`scripts/r80_ideal.py`, results/r80_ideal.json): a₀ ≫ 0 with a₀O = 𝔇⁻¹ is sought among a₁·⟨−1, real cyclotomic units ξ_a⟩ (a₁ an explicit real generator of 𝔇⁻¹).  m = 165: sign map of the cyclotomic units has rank 35 < 40 and misses the signs of a₁: no totally positive generator in this subgroup (inconclusive for the full unit group); m = 200: 2 lattice(s) (kernel of the sign map of dimension 1); LLL finds vectors of norm 4, 4 in L: **killed**; m = 220: sign map of the cyclotomic units has rank 35 < 40 and misses the signs of a₁: no totally positive generator in this subgroup (inconclusive for the full unit group); m = 300: sign map of the cyclotomic units has rank 37 < 40 and misses the signs of a₁: no totally positive generator in this subgroup (inconclusive for the full unit group).  The non-principal classes need the class group of a field of degree 80 (not attempted; bnfinit already failed in degree 72, PLAN 8.31).

## 6. The cheapest target (5; 40; 20, 20)

Surviving prime orders: 2, 3, 5, 7, 11, 13, 41.  Types with q ≥ 7: 7-(10,20)-10; 7-(11,14)-11; 7-(12,8)-8; 11-(8,0)-0; 13-(6,8)-6; 41-(2,0)-0.  Fixed-point-free types: 2-(80,0)-0, 3-(40,0)-0, 5-(20,0)-0, 11-(8,0)-0, 41-(2,0)-0.

Hermitian structures of rank ≤ 2 for this target: m = 41 (rank 2, unramified); m = 55 (rank 2, 5 ramified); m = 75 (rank 2, 5 ramified); m = 88 (rank 2, unramified); m = 100 (rank 2, 5 ramified); m = 123 (rank 1, unramified); m = 132 (rank 2, unramified); m = 164 (rank 1, unramified); m = 165 (rank 1, 5 ramified); m = 176 (rank 1, unramified); m = 200 (rank 1, 5 ramified); m = 220 (rank 1, 5 ramified); m = 264 (rank 1, unramified); m = 300 (rank 1, 5 ramified).

| m | rank | 5 in ℚ(ζ_m) | genera (patterns) | mass of each genus | status |
|---|---|---|---|---|---|
| 41 | 2 | unramified | 3 | 10^14.51, 10^28.49, 10^14.51 | not enumerable |
| 55 | 2 | ramified | √5-modular genus (other local types not computed) | 10^10.88 | not enumerable |
| 75 | 2 | ramified | √5-modular genus (other local types not computed) | 10^10.81 | not enumerable |
| 88 | 2 | unramified | 3 | 10^14.05, 10^28.03, 10^14.05 | not enumerable |
| 100 | 2 | ramified | √5-modular genus (other local types not computed) | 10^13.56 | not enumerable |
| 123 | 1 | unramified | 2 | 10^4.53, 10^4.53 | not enumerable |
| 132 | 2 | unramified | 3 | 10^11.31, 10^25.29, 10^11.31 | not enumerable |
| 164 | 1 | unramified | 2 | 10^5.70, 10^5.70 | not enumerable |
| 165 | 1 | ramified | 1 (𝔞 = (√5) forced) | 842/3 ≈ 281 | mass < 10^4: 92620 Hermitian classes per genus if non-empty; needs Cl(ℚ(ζ_m)) |
| 176 | 1 | unramified | 2 | 10^5.22, 10^5.22 | not enumerable |
| 200 | 1 | ramified | 1 (𝔞 = (√5) forced) | 2981561/40 ≈ 74539 | mass ≥ 10^4 |
| 220 | 1 | ramified | 5 (c = [[0, 4], [1, 3], [2, 2], [3, 1], [4, 0]]) | 42811/11 ≈ 3892 | mass < 10^4: 856220 Hermitian classes per genus if non-empty; needs Cl(ℚ(ζ_m)) |
| 264 | 1 | unramified | 6 | 10^3.85, 10^3.85, 10^3.85, 10^3.85, 10^3.85, 10^3.85 | enumerable by mass (< 10^4), needs Cl(ℚ(ζ_m)) |
| 300 | 1 | ramified | 1 (𝔞 = (√5) forced) | 261481/60 ≈ 4358 | mass < 10^4: 1307405 Hermitian classes per genus if non-empty; needs Cl(ℚ(ζ_m)) |

## Summary

* 10 targets (p = 5: 10; k ≤ 40).
* **Primes q ≥ 11 that can divide |Aut L| for some target: 11, 13, 41.  No prime 19 ≤ q ≤ 79 other than 41 is possible for any target (proof).**
* **q = 41 survives only as 41-(2,0)-0 and only for the two targets (5; 40; 20, 20) and (5; 40; 22, 22)** (rank 2 over ℤ[ζ₄₁], f = ord₄₁(5) = 20, two primes of K⁺ over 5, both inert in K/K⁺; Lemma C gives k = 20(a₁ + a₂), Lemma D a₁ + a₂ even; T0 passes, and 41 | gcd of the theta coefficients of (5; 40; 22, 22)).  41-(1,40) is excluded by Hermite for every target.  Excluded at p ≠ 5 by C/D.  Genus masses (three patterns (2,0), (1,1), (0,2)): standard mass 10^14.51, total 10^28.49 — not enumerable.
* **q = 17 survives only as 17-(5,0)-0 (fixed-point-free, Hermitian rank 5 over ℤ[ζ₁₇]) and only at level p = 17 = q (0 of the p = 17 targets); every 17-(n_q, n₁) with n₁ > 0 is excluded by Hermite, and 17-(5,0)-0 at p ≠ 17 by parity (B).**  q = 11: 11-(7,10)-s (3 targets) and 11-(8,0)-0 (2 targets, Hermitian rank 8).  q = 13: only 13-(6,8)-s (10 targets).
* (5; 40; 20, 20): prime orders 2, 3, 5, 7, 11, 13, 41; types with q ≥ 7: 7-(10,20), 7-(11,14), 7-(12,8), 11-(8,0), 13-(6,8), 41-(2,0).  Hermitian structures of rank ≤ 2: rank 2 over ℚ(ζ_m), m = 41, 55, 75, 88, 100, 132 (masses ≥ 10^10.8, not enumerable) and ideal lattices over ℚ(ζ_m), m = 123, 164, 165, 176, 200, 220, 264, 300.  Among the ideal-lattice genera, m = 165 (𝔞 = (√5) forced; mass 842/3, 92620 Hermitian classes), 220, 264 and 300 have mass < 10^4; they are not enumerated here (class group of a degree-80 field needed).
* Ideal lattices are not special to the cheapest target: every rank-1 genus has mass h⁻(m)/|μ_K| (281 to 5.1·10^5), so any target passing T0 mod lcm(2, m), (b) and the pattern condition has such a genus (counts in the table of §5).

## Data for the summary

* Genera of Hermitian rank ≤ 2 with mass < 10^4 (all of rank 1, i.e. ideal lattices; the mass of a rank-1 genus is std_mass(m, 1) = h⁻(m)/|μ_K| whatever the target, for every admissible pattern; * = p ramified, 𝔞 = 𝔠𝔠̄ patterns, genus assumed non-empty):
  * m = 165: mass 842/3 ≈ 281 per genus, 92620 Hermitian classes per genus; 2 targets: (5; 40; 20, 20)*, (5; 40; 22, 22)*
  * m = 220: mass 42811/11 ≈ 3892 per genus, 856220 Hermitian classes per genus; 2 targets: (5; 40; 20, 20)*, (5; 40; 22, 22)*
  * m = 264: mass 42625/6 ≈ 7104 per genus, 1875500 Hermitian classes per genus; 2 targets: (5; 40; 20, 20), (5; 40; 22, 22)
  * m = 300: mass 261481/60 ≈ 4358 per genus, 1307405 Hermitian classes per genus; 6 targets: (5; 28; 16, 26)*, (5; 32; 18, 24)*, (5; 36; 20, 20)*, (5; 36; 20, 22)*, (5; 40; 20, 20)*, (5; 40; 22, 22)*
* Rank 2 (φ(m) = 40): smallest mass of any genus over all targets: 10^11.31.
* Rank 1 (ideal lattices): mass·|μ_K| is the exact number of Hermitian classes in the genus (= h⁻(m) here); up to ℤ-isometry roughly a factor φ(m) = 80 fewer (Galois action).  Enumerating them needs the class group of ℚ(ζ_m) (degree 80), which was not attempted.
