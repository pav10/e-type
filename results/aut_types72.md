# Types of automorphisms of prime order of the rank-72 prime-level targets

Generated entirely by `scripts/aut_types72.py` (a few seconds); do not edit by hand.  Method: G. Nebe, *Automorphisms of extremal unimodular lattices in dimension 72* (arXiv:1409.8473), §3, adapted to p-elementary lattices.  Targets: results/theta_targets72.md.

## Setting and lemmas

L is an even lattice of rank n, p a prime with pL* ⊆ L, det L = p^k, min L ≥ m, min L* ≥ m'/p (p = 1: L unimodular).
σ ∈ Aut(L) has prime order q; F = L ∩ ker(σ − 1) (rank n_1), Z = L ∩ F^⊥ (rank (q − 1)n_q, a ℤ[ζ_q]-lattice of rank n_q),
π_F, π_Z the orthogonal projections, and [L : F ⊕ Z] = q^s.  Type: q-(n_q, n_1)-s.  K = ℚ(ζ_q), K⁺ its real subfield,
𝔓 = (1 − ζ_q), f = ord_q(p).  All statements below are proved; each was checked on the Leech lattice and on Γ72
(all known automorphism types survive; asserted in the script).

**Lemma A (glue and determinants).** (i) L/(F ⊕ Z) ≅ π_F(L)/F ≅ π_Z(L)/Z is elementary abelian of order q^s with trivial
σ-action, and s ≤ min(n_1, n_q).  (ii) π_F(L)* = L* ∩ ℚF and π_Z(L)* = L* ∩ ℚZ.  (iii) σ has the same type on L and on L*.
(iv) det F = q^s p^(k_F), det Z = q^s p^(k_Z) with k_F + k_Z = k, 0 ≤ k_F ≤ n_1, 0 ≤ k_Z ≤ (q − 1)n_q.

*Proof.* (i) q·x = (1 + σ + … + σ^(q−1))x + (q − 1 − σ − … − σ^(q−1))x ∈ F ⊕ Z, and (1 − σ)L ⊆ Z, so π_Z(L)/Z is killed
by 𝔓: it is a quotient of Z𝔓⁻¹/Z ≅ F_q^(n_q); and π_F(L)/F is a subgroup of q⁻¹F/F.  (ii) for x ∈ ℚF, (x, π_F(l)) = (x, l).
(iii) L* ∩ ℚF and L* ∩ ℚZ are the lattices F, Z of L*, of determinants q^(2s)/det F and q^(2s)/det Z by (ii); their product
is q^(4s)/(q^(2s) det L) = q^(2s') det L* with s' the invariant of L*, so s' = s.  (iv) F ⊆ L* ∩ ℚF ⊆ p⁻¹F (as pL* ⊆ L), so
the index p^(k_F) := [L* ∩ ℚF : F] satisfies 0 ≤ k_F ≤ n_1 and det F = p^(2k_F) det(L* ∩ ℚF) = p^(2k_F) q^(2s)/det F.
Same for Z; det F det Z = q^(2s) p^k. ∎

**Lemma H (Hermite).** With G ∈ {F, Z}, N = rank G: m ≤ γ_N (q^s p^(k_G))^(1/N) and m'/p ≤ γ_N (q^s p^(−k_G))^(1/N).

*Proof.* min G ≥ min L ≥ m; L* ∩ ℚG ⊆ L* has minimum ≥ m'/p and determinant q^(2s)/det G = q^s p^(−k_G) (Lemma A). ∎
Multiplying the two: m m'/p ≤ γ_N² q^(2s/N), so 72 ≤ γ_N² q^(2s/N) for the targets.  γ_N is bounded by the exact value
(N ≤ 8, N = 24), by the Cohn–Elkies table (9 ≤ N ≤ 36; printed values + 10⁻⁵) and by Levenshtein's bound (N > 36).

**Lemma B (parity).** (i) q odd, q ≠ p: s ≡ n_q (mod 2).  (ii) q = p odd: k_Z + s ≡ n_q (mod 2).  (iii) q = 2, p odd:
s ≡ n_1 ≡ n_q (mod 2).  (iv) p and q odd: n_1 is even.

*Proof.* The Hermitian dual of Z is Z^# = 𝔓^(q−2) Z* (the different of K is 𝔓^(q−2)).  Write the Jordan decomposition of
Z at 𝔓 as ⊥ Z_j with Z_j* = 𝔓^(−j) Z_j; then Z_j^# = 𝔓^(q−2−j) Z_j, and a 𝔓^i-modular Hermitian lattice with i odd has
even rank (π^(−i)h reduces to a non-degenerate alternating form, K/K⁺ being ramified at 𝔓 with odd residue characteristic).
So rank Z_j is even for j even, and v_q(det Z) = Σ j·rank Z_j ≡ Σ_(j odd) rank Z_j ≡ n_q (mod 2).  For q ≠ p,
v_q(det Z) = s; for q = p it is s + k_Z.  (iii), (iv): an even ℤ₂-lattice has a unimodular Jordan component of even rank. ∎

**Lemma C (the F_p[σ]-module L*/L), q ≠ p odd.** L*/L ≅ D_p(F) ⊕ D_p(Z) with σ trivial on D_p(F) ≅ F_p^(k_F), and
D_p(Z) ≅ ⊕_(𝔭 | p) (O_K/𝔭)^(a_𝔭) with 0 ≤ a_𝔭 ≤ n_q and a_𝔭̄ = a_𝔭.  Hence f | k_Z, and 2f | k_Z if f is odd.

*Proof.* L ⊗ ℤ_p = F_p ⊥ Z_p since q is a unit; D_p(Z) is a module over O_K/p = ⊕ O_K/𝔭 with at most n_q generators, and
the discriminant form pairs the 𝔭-part perfectly with the 𝔭̄-part.  The primes over p are permuted freely by complex
conjugation iff −1 ∉ ⟨p⟩ mod q iff f is odd. ∎

**Lemma D (norm residue symbol), q ≠ p odd, s = 0.** If f is even then k_Z/f = Σ a_𝔭 ≡ (n_q/2)(q − 1)/2 (mod 2).
In particular, for n_1 = 0 and n = 72 (and q ≠ p odd): 2·ord_q(p) divides k.

*Proof.* Let d ∈ K⁺ be the determinant of the Hermitian form h on ℚZ.  By reciprocity Π_v (d, K/K⁺)_v = 1.  d is totally
positive, so the symbols at infinity are 1; at a finite prime 𝔭⁺ ≠ 𝔓⁺ the symbol is 1 if 𝔭⁺ splits and (−1)^(v(d)) if it is
inert, and v_(𝔭⁺)(d) ≡ a_𝔭 for 𝔭 | p and ≡ 0 otherwise (Z is unimodular outside pq).  For s = 0 the lattice Z_q is
𝔓^(q−2)-modular in the Hermitian sense, i.e. of odd scale, hence an orthogonal sum of n_q/2 hyperbolic planes (Jacobowitz),
and d ∈ (−1)^(n_q/2) N(K_𝔓); −1 is a local norm iff q ≡ 1 (mod 4).  If f is odd all primes over p split in K/K⁺ and the
statement is Lemma C.  ∎
*Checks:* K₁₂ (p = 3, k = 6) with q = 7, n_q = 2 (f = 6, k/f = 1 ≡ 1·3); D₄ (p = 2, k = 2) with q = 3 (1 ≡ 1·1);
BW₁₆ (p = 2, k = 8) with q = 5 (2 ≡ 2·2) and q = 3 (4 ≡ 4·1); the 3-modular rank 24 lattices with q = 13 (f = 3, 6 | 12);
and, independently, on the targets themselves: the odd primes dividing every coefficient of θ_L and θ_(L*(5)) are exactly
the q allowed by B–D (table "Rank 1 and rank 2" below; asserted in the script).

**Lemma E.** q ≠ p, both odd (or p = 1): F is an even lattice with F*/F ≅ F_q^s ⊕ F_p^(k_F); the genus must exist
(n_1 even, det·(−1)^(n_1/2) ≡ 1 mod 4, oddity formula n_1 + Σ_r [a_r(r − 1) + 4·[ε_r = −]] ≡ 0 mod 8 with the signs tied to
the determinant; Conway–Sloane, Ch. 15, Thm 11).  Only the necessity of these conditions is used.

**Lemma T (theta series mod q).** For every j, #{v ∈ F : (v,v) = j} ≡ #{v ∈ L : (v,v) = j} (mod q), and the same for
(L* ∩ ℚF, L*).  *Proof:* σ permutes the vectors of norm j of L and its fixed points are those in F. ∎
T0: if n_1 = 0, every coefficient of θ_L and θ_(L*(p)) is divisible by q (and by lcm(2, m) if σ has order m and
characteristic polynomial a power of Φ_m, since then ⟨−σ⟩ acts freely on L∖{0}).
T1: for n_1 > 0 the number of vectors of norm ≤ R of F is at least 1 + Σ_(j ≤ R) r_j, r_j the least even non-negative
residue of the j-th coefficient, and at most (1 + 2√(R/m))^(n_1) (disjoint balls of radius √m/2); for n_1 ≤ 8 the number
of minimal vectors is at most the lattice kissing number.  T is applied where the theta series is unique (p = 1, p = 5).

**Not used / not proved here.** For q = 2, 3, 5 (and for 7-(10,12)-s) many types survive; Nebe's further tools (enumeration
of the genus of F, Lemma 2.3 on 3-elementary lattices, extremal bounds for modular lattices) were not applied, and an LP
bound for θ_F with the congruences of Lemma T was not attempted.  The lists for q ≤ 7 are therefore necessary conditions only.

## Checks of the tests on known lattices

* Leech lattice (check): all 16 known types of elements of prime order survive every test.  gcd of the theta coefficients = 65520 = [2, 4; 3, 2; 5, 1; 7, 1; 13, 1]; its odd prime divisors are exactly the odd q with a fixed-point-free type passing A–E, H: [3, 5, 7, 13].
* Γ72, extremal even unimodular of rank 72 (check): all 9 known types of elements of prime order survive every test.  gcd of the theta coefficients = 138181680 = [2, 4; 3, 3; 5, 1; 7, 1; 13, 1; 19, 1; 37, 1]; its odd prime divisors are exactly the odd q with a fixed-point-free type passing A–E, H: [3, 5, 7, 13, 19, 37].
* Γ72 against Nebe, Theorem 3.4 (odd q): every type allowed there survives here.  Types surviving here that Nebe excludes by further arguments (enumeration of the genus of F, Lemma 2.3, bounds for modular lattices, ideal lattices for q = 71; none of these is implemented here): 3-(15,42)-15, 3-(16,40)-14, 3-(16,40)-16, 3-(17,38)-15, 3-(17,38)-17, 3-(24,24)-16, 3-(24,24)-18, 3-(24,24)-20, 3-(24,24)-22, 3-(25,22)-17, 3-(25,22)-19, 3-(25,22)-21, 3-(26,20)-16, 3-(26,20)-18, 3-(27,18)-15, 3-(27,18)-17, 3-(28,16)-16, 5-(15,12)-9, 5-(15,12)-11, 7-(9,18)-9, 7-(10,12)-8, 7-(10,12)-10, 7-(11,6)-5, 11-(6,12)-6, 17-(4,8)-4, 71-(1,2)-1.

### Leech lattice (check)

n = 24, p = 1, k = 0, min L ≥ 4, min L* ≥ 4.

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | – | 2-(8,16)-8 [0]<br>2-(9,15)-9 [0]<br>2-(10,14)-10 [0]<br>2-(11,13)-9 [0]; 2-(11,13)-11 [0]<br>2-(12,12)-8 [0]; 2-(12,12)-10 [0]; 2-(12,12)-12 [0]<br>2-(13,11)-9 [0]; 2-(13,11)-11 [0]<br>2-(14,10)-10 [0]<br>2-(15,9)-9 [0]<br>2-(16,8)-8 [0]<br>2-(24,0)-0 [0] | 1: Hermite [Z]<br>2–7: Hermite [F, Z]<br>17–23: Hermite [F] |
| 3 | – | 3-(6,12)-6 [0]<br>3-(7,10)-7 [0]<br>3-(8,8)-6 [0]; 3-(8,8)-8 [0]<br>3-(9,6)-5 [0]<br>3-(12,0)-0 [0] | 1–4,10–11: Hermite [F]<br>5: Hermite [F, Z] |
| 5 | – | 5-(4,8)-4 [0]<br>5-(5,4)-3 [0]<br>5-(6,0)-0 [0] | 1–3: Hermite [F] |
| 7 | – | 7-(3,6)-3 [0]<br>7-(4,0)-0 [0] | 1–2: Hermite [F] |
| 11 | – | 11-(2,4)-2 [0] | 1: Hermite [F] |
| 13 | – | 13-(2,0)-0 [0] | 1: Hermite [F] |
| 17 | – | **none** | 1: Hermite [F] |
| 19 | – | **none** | 1: Hermite [F] |
| 23 | – | 23-(1,2)-1 [0] | – |

### Γ72, extremal even unimodular of rank 72 (check)

n = 72, p = 1, k = 0, min L ≥ 8, min L* ≥ 8.

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | – | 2-(24,48)-24 [0]<br>2-(25,47)-25 [0]<br>2-(26,46)-24 [0]; 2-(26,46)-26 [0]<br>2-(27,45)-25 [0]; 2-(27,45)-27 [0]<br>2-(28,44)-24 [0]; 2-(28,44)-26 [0]; 2-(28,44)-28 [0]<br>2-(29,43)-25 [0]; 2-(29,43)-27 [0]; 2-(29,43)-29 [0]<br>2-(30,42)-24 [0]; 2-(30,42)-26 [0]; 2-(30,42)-28 [0]; 2-(30,42)-30 [0]<br>2-(31,41)-23 [0]; 2-(31,41)-25 [0]; 2-(31,41)-27 [0]; 2-(31,41)-29 [0]; 2-(31,41)-31 [0]<br>2-(32,40)-22 [0]; 2-(32,40)-24 [0]; 2-(32,40)-26 [0]; 2-(32,40)-28 [0]; 2-(32,40)-30 [0]; 2-(32,40)-32 [0]<br>2-(33,39)-23 [0]; 2-(33,39)-25 [0]; 2-(33,39)-27 [0]; 2-(33,39)-29 [0]; 2-(33,39)-31 [0]; 2-(33,39)-33 [0]<br>2-(34,38)-22 [0]; 2-(34,38)-24 [0]; 2-(34,38)-26 [0]; 2-(34,38)-28 [0]; 2-(34,38)-30 [0]; 2-(34,38)-32 [0]; 2-(34,38)-34 [0]<br>2-(35,37)-21 [0]; 2-(35,37)-23 [0]; 2-(35,37)-25 [0]; 2-(35,37)-27 [0]; 2-(35,37)-29 [0]; 2-(35,37)-31 [0]; 2-(35,37)-33 [0]; 2-(35,37)-35 [0]<br>2-(36,36)-20 [0]; 2-(36,36)-22 [0]; 2-(36,36)-24 [0]; 2-(36,36)-26 [0]; 2-(36,36)-28 [0]; 2-(36,36)-30 [0]; 2-(36,36)-32 [0]; 2-(36,36)-34 [0]; 2-(36,36)-36 [0]<br>2-(37,35)-21 [0]; 2-(37,35)-23 [0]; 2-(37,35)-25 [0]; 2-(37,35)-27 [0]; 2-(37,35)-29 [0]; 2-(37,35)-31 [0]; 2-(37,35)-33 [0]; 2-(37,35)-35 [0]<br>2-(38,34)-22 [0]; 2-(38,34)-24 [0]; 2-(38,34)-26 [0]; 2-(38,34)-28 [0]; 2-(38,34)-30 [0]; 2-(38,34)-32 [0]; 2-(38,34)-34 [0]<br>2-(39,33)-23 [0]; 2-(39,33)-25 [0]; 2-(39,33)-27 [0]; 2-(39,33)-29 [0]; 2-(39,33)-31 [0]; 2-(39,33)-33 [0]<br>2-(40,32)-22 [0]; 2-(40,32)-24 [0]; 2-(40,32)-26 [0]; 2-(40,32)-28 [0]; 2-(40,32)-30 [0]; 2-(40,32)-32 [0]<br>2-(41,31)-23 [0]; 2-(41,31)-25 [0]; 2-(41,31)-27 [0]; 2-(41,31)-29 [0]; 2-(41,31)-31 [0]<br>2-(42,30)-24 [0]; 2-(42,30)-26 [0]; 2-(42,30)-28 [0]; 2-(42,30)-30 [0]<br>2-(43,29)-25 [0]; 2-(43,29)-27 [0]; 2-(43,29)-29 [0]<br>2-(44,28)-24 [0]; 2-(44,28)-26 [0]; 2-(44,28)-28 [0]<br>2-(45,27)-25 [0]; 2-(45,27)-27 [0]<br>2-(46,26)-24 [0]; 2-(46,26)-26 [0]<br>2-(47,25)-25 [0]<br>2-(48,24)-24 [0]<br>2-(72,0)-0 [0] | 1–17: Hermite [Z]<br>18–23: Hermite [F, Z]<br>49–71: Hermite [F] |
| 3 | – | 3-(15,42)-15 [0]<br>3-(16,40)-14 [0]; 3-(16,40)-16 [0]<br>3-(17,38)-15 [0]; 3-(17,38)-17 [0]<br>3-(18,36)-14 [0]; 3-(18,36)-16 [0]; 3-(18,36)-18 [0]<br>3-(19,34)-15 [0]; 3-(19,34)-17 [0]; 3-(19,34)-19 [0]<br>3-(20,32)-14 [0]; 3-(20,32)-16 [0]; 3-(20,32)-18 [0]; 3-(20,32)-20 [0]<br>3-(21,30)-15 [0]; 3-(21,30)-17 [0]; 3-(21,30)-19 [0]; 3-(21,30)-21 [0]<br>3-(22,28)-16 [0]; 3-(22,28)-18 [0]; 3-(22,28)-20 [0]; 3-(22,28)-22 [0]<br>3-(23,26)-15 [0]; 3-(23,26)-17 [0]; 3-(23,26)-19 [0]; 3-(23,26)-21 [0]; 3-(23,26)-23 [0]<br>3-(24,24)-16 [0]; 3-(24,24)-18 [0]; 3-(24,24)-20 [0]; 3-(24,24)-22 [0]; 3-(24,24)-24 [0]<br>3-(25,22)-17 [0]; 3-(25,22)-19 [0]; 3-(25,22)-21 [0]<br>3-(26,20)-16 [0]; 3-(26,20)-18 [0]<br>3-(27,18)-15 [0]; 3-(27,18)-17 [0]<br>3-(28,16)-16 [0]<br>3-(36,0)-0 [0] | 1–9: Hermite [Z]<br>10–14: Hermite [F, Z]<br>29–35: Hermite [F] |
| 5 | – | 5-(9,36)-9 [0]<br>5-(10,32)-10 [0]<br>5-(11,28)-11 [0]<br>5-(12,24)-12 [0]<br>5-(13,20)-11 [0]; 5-(13,20)-13 [0]<br>5-(14,16)-10 [0]; 5-(14,16)-12 [0]; 5-(14,16)-14 [0]<br>5-(15,12)-9 [0]; 5-(15,12)-11 [0]<br>5-(16,8)-8 [0]<br>5-(18,0)-0 [0] | 1–4: Hermite [Z]<br>5–8: Hermite [F, Z]<br>17: Hermite [F] |
| 7 | – | 7-(9,18)-9 [0]<br>7-(10,12)-8 [0]; 7-(10,12)-10 [0]<br>7-(11,6)-5 [0]<br>7-(12,0)-0 [0] | 1–3: Hermite [Z]<br>4–5: Hermite [F, Z]<br>6–8: Hermite [F] |
| 11 | – | 11-(6,12)-6 [0] | 1–2: Hermite [Z]<br>3–5,7: Hermite [F] |
| 13 | – | 13-(6,0)-0 [0] | 1: Hermite [Z]<br>2–5: Hermite [F] |
| 17 | – | 17-(4,8)-4 [0] | 1: Hermite [Z]<br>2–3: Hermite [F] |
| 19 | – | 19-(4,0)-0 [0] | 1: Hermite [Z]<br>2–3: Hermite [F] |
| 23 | – | **none** | 1–3: Hermite [F] |
| 29 | – | **none** | 1–2: Hermite [F] |
| 31 | – | **none** | 1–2: Hermite [F] |
| 37 | – | 37-(2,0)-0 [0] | 1: Hermite [F] |
| 41 | – | **none** | 1: Hermite [F] |
| 43 | – | **none** | 1: Hermite [F] |
| 47 | – | **none** | 1: Hermite [F] |
| 53 | – | **none** | 1: Hermite [F] |
| 59 | – | **none** | 1: Hermite [F] |
| 61 | – | **none** | 1: Hermite [F] |
| 67 | – | **none** | 1: Hermite [F] |
| 71 | – | 71-(1,2)-1 [0] | – |
| 73 | – | **none** | 1: structure (B) |

## Targets

### p = 5, det 5^34, min L = 18, min L*(5) = 20  (kissing numbers 25257310000, 50631009480)

n = 72, p = 5, k = 34, min L ≥ 18, min L* ≥ 4.

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | 2-(27,45)-27 [21]<br>2-(28,44)-26 [21]; 2-(28,44)-28 [20–21]<br>2-(29,43)-27 [20–21]; 2-(29,43)-29 [19–21]<br>2-(30,42)-26 [20]; 2-(30,42)-28 [19–21]; 2-(30,42)-30 [18–22]<br>2-(31,41)-27 [19–20]; 2-(31,41)-29 [18–21]; 2-(31,41)-31 [17–22]<br>2-(32,40)-26 [19]; 2-(32,40)-28 [18–20]; 2-(32,40)-30 [17–21]; 2-(32,40)-32 [16–22]<br>2-(33,39)-27 [18–19]; 2-(33,39)-29 [17–20]; 2-(33,39)-31 [16–21]; 2-(33,39)-33 [15–22]<br>2-(34,38)-26 [18]; 2-(34,38)-28 [17–19]; 2-(34,38)-30 [16–20]; 2-(34,38)-32 [15–21]; 2-(34,38)-34 [14–22]<br>2-(35,37)-25 [18]; 2-(35,37)-27 [17–19]; 2-(35,37)-29 [16–20]; 2-(35,37)-31 [15–20]; 2-(35,37)-33 [14–21]; 2-(35,37)-35 [13–22]<br>2-(36,36)-24 [17]; 2-(36,36)-26 [16–18]; 2-(36,36)-28 [16–18]; 2-(36,36)-30 [15–19]; 2-(36,36)-32 [14–20]; 2-(36,36)-34 [13–21]; 2-(36,36)-36 [12–22]<br>2-(37,35)-25 [16]; 2-(37,35)-27 [15–17]; 2-(37,35)-29 [14–18]; 2-(37,35)-31 [14–19]; 2-(37,35)-33 [13–20]; 2-(37,35)-35 [12–21]<br>2-(38,34)-26 [16]; 2-(38,34)-28 [15–17]; 2-(38,34)-30 [14–18]; 2-(38,34)-32 [13–19]; 2-(38,34)-34 [12–20]<br>2-(39,33)-27 [15–16]; 2-(39,33)-29 [14–17]; 2-(39,33)-31 [13–18]; 2-(39,33)-33 [12–19]<br>2-(40,32)-26 [15]; 2-(40,32)-28 [14–16]; 2-(40,32)-30 [13–17]; 2-(40,32)-32 [12–18]<br>2-(41,31)-27 [14–15]; 2-(41,31)-29 [13–16]; 2-(41,31)-31 [12–17]<br>2-(42,30)-26 [14]; 2-(42,30)-28 [13–15]; 2-(42,30)-30 [12–16]<br>2-(43,29)-27 [13–14]; 2-(43,29)-29 [13–15]<br>2-(44,28)-26 [13]; 2-(44,28)-28 [13–14]<br>2-(45,27)-27 [13]<br>2-(72,0)-0 [0] | 1–6: Hermite [Z]<br>7: Hermite [L*∩QZ, Z]<br>8–26: Hermite [F, L*∩QF, L*∩QZ, Z]<br>46–65: Hermite [F, L*∩QF]<br>66–71: Hermite [F] |
| 3 | 2 | 3-(17,38)-17 [18]<br>3-(18,36)-18 [16,18]<br>3-(19,34)-17 [16]; 3-(19,34)-19 [14,16,18]<br>3-(20,32)-18 [14,16]; 3-(20,32)-20 [12,14,16]<br>3-(21,30)-17 [14]; 3-(21,30)-19 [12,14,16]; 3-(21,30)-21 [12,14,16]<br>3-(22,28)-18 [12,14]; 3-(22,28)-20 [12,14]; 3-(22,28)-22 [10,12,14,16]<br>3-(23,26)-17 [12]; 3-(23,26)-19 [12]; 3-(23,26)-21 [10,12,14]; 3-(23,26)-23 [8,10,12,14,16]<br>3-(24,24)-18 [12]; 3-(24,24)-20 [10,12]; 3-(24,24)-22 [8,10,12,14]; 3-(24,24)-24 [8,10,12,14,16]<br>3-(25,22)-17 [10]; 3-(25,22)-19 [10,12]; 3-(25,22)-21 [8,10,12]<br>3-(26,20)-18 [8,10]; 3-(26,20)-20 [8,10,12]<br>3-(27,18)-17 [8]<br>3-(28,16)-16 [8] | 1–3: Hermite [Z]<br>4,6–13: Hermite [F, L*∩QF, Z]<br>5,14–16: Hermite [F, L*∩QF, L*∩QZ, Z]<br>29–33: Hermite [F, L*∩QF]<br>34–35: Hermite [F]<br>36: structure (D) |
| 5 | – | 5-(12,24)-12 [12]<br>5-(13,20)-12 [9]; 5-(13,20)-13 [8,10]<br>5-(14,16)-11 [7]; 5-(14,16)-12 [6,8]; 5-(14,16)-13 [5,7,9]; 5-(14,16)-14 [4,6,8,10]<br>5-(15,12)-10 [5]; 5-(15,12)-11 [4,6]; 5-(15,12)-12 [3,5,7]<br>5-(16,8)-8 [4]<br>5-(18,0)-0 [0] | 1: Hermite [Z]<br>2–6: Hermite [F, L*∩QF, Z]<br>7–11,17: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(10,12)-10 [4] | 1: Hermite [Z]<br>2: Hermite [F, L*∩QF, Z]<br>3–9,11: Hermite [F, L*∩QF]<br>12: structure (C) |
| 11 | 5 | **none** | 1–5: Hermite [F, L*∩QF]<br>6: Hermite [F]<br>7: structure (B,C) |
| 13 | 4 | **none** | 1: Hermite [F, L*∩QF, Z]<br>2–5: Hermite [F, L*∩QF]<br>6: structure (C) |
| 17 | 16 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: Hermite [F] |
| 19 | 9 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: structure (C) |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F]<br>3: structure (B,C) |
| 29 | 14 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 3 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 37 | 36 | **none** | 1: Hermite [L*∩QF]<br>2: structure (C) |
| 41 | 20 | **none** | 1: Hermite [F] |
| 43 | 42 | **none** | 1: structure (B,C) |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |
| 67 | 22 | **none** | 1: structure (B,C) |
| 71 | 5 | **none** | 1: structure (B,C) |
| 73 | 72 | **none** | 1: structure (B) |

### p = 5, det 5^32, min L = 18, min L*(5) = 20  (kissing numbers 151543860000, 1743234480)

n = 72, p = 5, k = 32, min L ≥ 18, min L* ≥ 4.

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | 2-(27,45)-27 [19]<br>2-(28,44)-26 [19]; 2-(28,44)-28 [18–19]<br>2-(29,43)-27 [18–19]; 2-(29,43)-29 [17–19]<br>2-(30,42)-26 [18]; 2-(30,42)-28 [17–19]; 2-(30,42)-30 [16–20]<br>2-(31,41)-27 [17–18]; 2-(31,41)-29 [16–19]; 2-(31,41)-31 [15–20]<br>2-(32,40)-26 [17]; 2-(32,40)-28 [16–18]; 2-(32,40)-30 [15–19]; 2-(32,40)-32 [14–20]<br>2-(33,39)-27 [16–17]; 2-(33,39)-29 [15–18]; 2-(33,39)-31 [14–19]; 2-(33,39)-33 [13–20]<br>2-(34,38)-26 [16]; 2-(34,38)-28 [15–17]; 2-(34,38)-30 [14–18]; 2-(34,38)-32 [13–19]; 2-(34,38)-34 [12–20]<br>2-(35,37)-25 [16]; 2-(35,37)-27 [15–17]; 2-(35,37)-29 [14–18]; 2-(35,37)-31 [13–18]; 2-(35,37)-33 [12–19]; 2-(35,37)-35 [12–20]<br>2-(36,36)-26 [16]; 2-(36,36)-28 [15–17]; 2-(36,36)-30 [14–18]; 2-(36,36)-32 [13–19]; 2-(36,36)-34 [13–19]; 2-(36,36)-36 [12–20]<br>2-(37,35)-25 [16]; 2-(37,35)-27 [15–17]; 2-(37,35)-29 [14–18]; 2-(37,35)-31 [14–19]; 2-(37,35)-33 [13–20]; 2-(37,35)-35 [12–20]<br>2-(38,34)-26 [16]; 2-(38,34)-28 [15–17]; 2-(38,34)-30 [14–18]; 2-(38,34)-32 [13–19]; 2-(38,34)-34 [12–20]<br>2-(39,33)-27 [15–16]; 2-(39,33)-29 [14–17]; 2-(39,33)-31 [13–18]; 2-(39,33)-33 [12–19]<br>2-(40,32)-26 [15]; 2-(40,32)-28 [14–16]; 2-(40,32)-30 [13–17]; 2-(40,32)-32 [12–18]<br>2-(41,31)-27 [14–15]; 2-(41,31)-29 [13–16]; 2-(41,31)-31 [12–17]<br>2-(42,30)-26 [14]; 2-(42,30)-28 [13–15]; 2-(42,30)-30 [12–16]<br>2-(43,29)-27 [13–14]; 2-(43,29)-29 [13–15]<br>2-(44,28)-26 [13]; 2-(44,28)-28 [13–14]<br>2-(45,27)-27 [13]<br>2-(72,0)-0 [0] | 1–5: Hermite [Z]<br>6,9: Hermite [F, Z]<br>7–8: Hermite [F, L*∩QZ, Z]<br>10–15,17–18: Hermite [F, L*∩QF, Z]<br>16,19–26: Hermite [F, L*∩QF, L*∩QZ, Z]<br>46–65: Hermite [F, L*∩QF]<br>66–71: Hermite [F] |
| 3 | 2 | 3-(17,38)-17 [16]<br>3-(18,36)-16 [16]; 3-(18,36)-18 [16]<br>3-(19,34)-17 [16]; 3-(19,34)-19 [14,16,18]<br>3-(20,32)-18 [14,16]; 3-(20,32)-20 [12,14,16]<br>3-(21,30)-17 [14]; 3-(21,30)-19 [12,14,16]; 3-(21,30)-21 [12,14,16]<br>3-(22,28)-18 [12,14]; 3-(22,28)-20 [12,14]; 3-(22,28)-22 [10,12,14,16]<br>3-(23,26)-17 [12]; 3-(23,26)-19 [12]; 3-(23,26)-21 [10,12,14]; 3-(23,26)-23 [8,10,12,14,16]<br>3-(24,24)-18 [12]; 3-(24,24)-20 [10,12]; 3-(24,24)-22 [8,10,12,14]; 3-(24,24)-24 [8,10,12,14,16]<br>3-(25,22)-17 [10]; 3-(25,22)-19 [10,12]; 3-(25,22)-21 [8,10,12]<br>3-(26,20)-18 [8,10]; 3-(26,20)-20 [8,10,12]<br>3-(27,18)-17 [8]<br>3-(28,16)-16 [8]<br>3-(36,0)-0 [0] | 1–2: Hermite [Z]<br>3–4: Hermite [F, Z]<br>5–15: Hermite [F, L*∩QF, Z]<br>16: Hermite [F, L*∩QF, L*∩QZ, Z]<br>29–33: Hermite [F, L*∩QF]<br>34–35: Hermite [F] |
| 5 | – | 5-(12,24)-12 [12]<br>5-(13,20)-12 [9]; 5-(13,20)-13 [8,10]<br>5-(14,16)-11 [7]; 5-(14,16)-12 [6,8]; 5-(14,16)-13 [5,7,9]; 5-(14,16)-14 [4,6,8,10]<br>5-(15,12)-10 [5]; 5-(15,12)-11 [4,6]; 5-(15,12)-12 [3,5,7]<br>5-(16,8)-8 [4]<br>5-(18,0)-0 [0] | 1: Hermite [Z]<br>2: Hermite [F, Z]<br>3–6: Hermite [F, L*∩QF, Z]<br>7–11,17: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(10,12)-10 [8] | 1: Hermite [Z]<br>2–3: Hermite [F, L*∩QF, Z]<br>4–9: Hermite [F, L*∩QF]<br>11: Hermite [F]<br>12: structure (C) |
| 11 | 5 | **none** | 1: Hermite [F, Z]<br>2–6: Hermite [F, L*∩QF]<br>7: Hermite [L*∩QF] |
| 13 | 4 | 13-(6,0)-0 [0] | 1: Hermite [F, L*∩QF, Z]<br>2–5: Hermite [F, L*∩QF] |
| 17 | 16 | **none** | 1–2: Hermite [F, L*∩QF]<br>3–4: Hermite [F] |
| 19 | 9 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: structure (C) |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F]<br>3: structure (B,C) |
| 29 | 14 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 3 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 37 | 36 | **none** | 1: Hermite [L*∩QF]<br>2: structure (C) |
| 41 | 20 | **none** | 1: Hermite [F, L*∩QF] |
| 43 | 42 | **none** | 1: structure (B,C) |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |
| 67 | 22 | **none** | 1: structure (B,C) |
| 71 | 5 | **none** | 1: Hermite [L*∩QF] |
| 73 | 72 | **none** | 1: structure (B) |

### p = 5, det 5^36, min L = 20, min L*(5) = 20  (kissing numbers 295069884480, 295069884480)

n = 72, p = 5, k = 36, min L ≥ 20, min L* ≥ 4.

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | 2-(28,44)-28 [22]<br>2-(29,43)-29 [21–22]<br>2-(30,42)-28 [21]; 2-(30,42)-30 [20–22]<br>2-(31,41)-29 [20–21]; 2-(31,41)-31 [19–22]<br>2-(32,40)-28 [20]; 2-(32,40)-30 [19–21]; 2-(32,40)-32 [18–22]<br>2-(33,39)-29 [19–20]; 2-(33,39)-31 [18–21]; 2-(33,39)-33 [17–22]<br>2-(34,38)-28 [19]; 2-(34,38)-30 [18–20]; 2-(34,38)-32 [17–21]; 2-(34,38)-34 [16–22]<br>2-(35,37)-29 [18–19]; 2-(35,37)-31 [17–20]; 2-(35,37)-33 [16–21]; 2-(35,37)-35 [15–22]<br>2-(36,36)-26 [18]; 2-(36,36)-28 [18]; 2-(36,36)-30 [17–19]; 2-(36,36)-32 [16–20]; 2-(36,36)-34 [15–21]; 2-(36,36)-36 [14–22]<br>2-(37,35)-29 [17–18]; 2-(37,35)-31 [16–19]; 2-(37,35)-33 [15–20]; 2-(37,35)-35 [14–21]<br>2-(38,34)-28 [17]; 2-(38,34)-30 [16–18]; 2-(38,34)-32 [15–19]; 2-(38,34)-34 [14–20]<br>2-(39,33)-29 [16–17]; 2-(39,33)-31 [15–18]; 2-(39,33)-33 [14–19]<br>2-(40,32)-28 [16]; 2-(40,32)-30 [15–17]; 2-(40,32)-32 [14–18]<br>2-(41,31)-29 [15–16]; 2-(41,31)-31 [14–17]<br>2-(42,30)-28 [15]; 2-(42,30)-30 [14–16]<br>2-(43,29)-29 [14–15]<br>2-(44,28)-28 [14]<br>2-(72,0)-0 [0] | 1–5: Hermite [Z]<br>6–7,9–19,21: Hermite [F, L*∩QF, Z]<br>8,20,22–27: Hermite [F, L*∩QF, L*∩QZ, Z]<br>45–64: Hermite [F, L*∩QF]<br>65–71: Hermite [F] |
| 3 | 2 | 3-(18,36)-18 [18]<br>3-(19,34)-19 [16,18]<br>3-(20,32)-18 [16]; 3-(20,32)-20 [16]<br>3-(21,30)-19 [14,16]; 3-(21,30)-21 [14,16]<br>3-(22,28)-18 [14]; 3-(22,28)-20 [14]; 3-(22,28)-22 [12,14,16]<br>3-(23,26)-21 [12,14]; 3-(23,26)-23 [10,12,14,16]<br>3-(24,24)-18 [12]; 3-(24,24)-20 [12]; 3-(24,24)-22 [10,12,14]; 3-(24,24)-24 [8,10,12,14,16]<br>3-(25,22)-19 [10,12]; 3-(25,22)-21 [10,12]<br>3-(26,20)-18 [10]; 3-(26,20)-20 [8,10,12]<br>3-(28,16)-16 [8]<br>3-(36,0)-0 [0] | 1–2: Hermite [Z]<br>3–16: Hermite [F, L*∩QF, Z]<br>17: Hermite [F, L*∩QF, L*∩QZ, Z]<br>27,29–33: Hermite [F, L*∩QF]<br>34–35: Hermite [F] |
| 5 | – | 5-(12,24)-12 [12]<br>5-(13,20)-13 [10]<br>5-(14,16)-12 [8]; 5-(14,16)-13 [7,9]; 5-(14,16)-14 [6,8,10]<br>5-(15,12)-11 [6]; 5-(15,12)-12 [5,7]<br>5-(16,8)-8 [4]<br>5-(18,0)-0 [0] | 1: Hermite [Z]<br>2–4: Hermite [F, L*∩QF, Z]<br>5–11,17: Hermite [F, L*∩QF] |
| 7 | 6 | 7-(10,12)-8 [6]; 7-(10,12)-10 [6]<br>7-(12,0)-0 [0] | 1,3–9,11: Hermite [F, L*∩QF]<br>2: Hermite [F, L*∩QF, Z] |
| 11 | 5 | **none** | 1–5: Hermite [F, L*∩QF]<br>6: Hermite [F]<br>7: structure (B,C) |
| 13 | 4 | **none** | 1–5: Hermite [F, L*∩QF]<br>6: structure (D) |
| 17 | 16 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: Hermite [F] |
| 19 | 9 | 19-(4,0)-0 [0] | 1–3: Hermite [F, L*∩QF] |
| 23 | 22 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F]<br>3: structure (B,C) |
| 29 | 14 | **none** | 1: Hermite [F, L*∩QF]<br>2: Hermite [F] |
| 31 | 3 | **none** | 1–2: Hermite [F, L*∩QF] |
| 37 | 36 | **none** | 1: Hermite [F, L*∩QF]<br>2: structure (D) |
| 41 | 20 | **none** | 1: Hermite [F] |
| 43 | 42 | **none** | 1: structure (B,C) |
| 47 | 46 | **none** | 1: structure (B,C) |
| 53 | 52 | **none** | 1: structure (B,C) |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 30 | **none** | 1: Hermite [F] |
| 67 | 22 | **none** | 1: structure (B,C) |
| 71 | 5 | **none** | 1: structure (B,C) |
| 73 | 72 | **none** | 1: structure (B) |

### p = 7, det 7^28, min L = 18, min L*(7) = 28

n = 72, p = 7, k = 28, min L ≥ 18, min L* ≥ 4  (test T not applied: the theta series is not unique).

| q | ord_q(p) | surviving types q-(n_q, n_1)-s [possible k_F] | excluded n_q: test that excludes every (s, k_F) |
|---|---|---|---|
| 2 | 1 | 2-(28,44)-28 [17]<br>2-(29,43)-27 [17]; 2-(29,43)-29 [16–18]<br>2-(30,42)-28 [16–17]; 2-(30,42)-30 [15–18]<br>2-(31,41)-27 [16]; 2-(31,41)-29 [15–17]; 2-(31,41)-31 [14–18]<br>2-(32,40)-26 [16]; 2-(32,40)-28 [15–16]; 2-(32,40)-30 [14–17]; 2-(32,40)-32 [14–18]<br>2-(33,39)-27 [15–16]; 2-(33,39)-29 [14–16]; 2-(33,39)-31 [13–17]; 2-(33,39)-33 [13–18]<br>2-(34,38)-26 [15]; 2-(34,38)-28 [14–16]; 2-(34,38)-30 [13–17]; 2-(34,38)-32 [12–17]; 2-(34,38)-34 [12–18]<br>2-(35,37)-25 [14–15]; 2-(35,37)-27 [14–15]; 2-(35,37)-29 [13–16]; 2-(35,37)-31 [12–17]; 2-(35,37)-33 [12–17]; 2-(35,37)-35 [11–18]<br>2-(36,36)-24 [14]; 2-(36,36)-26 [14]; 2-(36,36)-28 [13–15]; 2-(36,36)-30 [12–16]; 2-(36,36)-32 [11–17]; 2-(36,36)-34 [11–17]; 2-(36,36)-36 [10–18]<br>2-(37,35)-25 [13–14]; 2-(37,35)-27 [13–14]; 2-(37,35)-29 [12–15]; 2-(37,35)-31 [11–16]; 2-(37,35)-33 [11–16]; 2-(37,35)-35 [10–17]<br>2-(38,34)-26 [13]; 2-(38,34)-28 [12–14]; 2-(38,34)-30 [11–15]; 2-(38,34)-32 [11–16]; 2-(38,34)-34 [10–16]<br>2-(39,33)-27 [12–13]; 2-(39,33)-29 [12–14]; 2-(39,33)-31 [11–15]; 2-(39,33)-33 [10–15]<br>2-(40,32)-26 [12]; 2-(40,32)-28 [12–13]; 2-(40,32)-30 [11–14]; 2-(40,32)-32 [10–14]<br>2-(41,31)-27 [12]; 2-(41,31)-29 [11–13]; 2-(41,31)-31 [10–14]<br>2-(42,30)-28 [11–12]; 2-(42,30)-30 [10–13]<br>2-(43,29)-27 [11]; 2-(43,29)-29 [10–12]<br>2-(44,28)-28 [11]<br>2-(72,0)-0 [0] | 1–3: Hermite [Z]<br>4–5: Hermite [L*∩QZ, Z]<br>6–7: Hermite [F, L*∩QZ, Z]<br>8–27: Hermite [F, L*∩QF, L*∩QZ, Z]<br>45–68: Hermite [F, L*∩QF]<br>69–71: Hermite [F] |
| 3 | 1 | 3-(17,38)-17 [14]<br>3-(18,36)-16 [14]; 3-(18,36)-18 [14]<br>3-(19,34)-17 [14]; 3-(19,34)-19 [12,14]<br>3-(20,32)-18 [12]; 3-(20,32)-20 [10,12,14]<br>3-(21,30)-17 [12]; 3-(21,30)-19 [10,12]; 3-(21,30)-21 [10,12,14]<br>3-(22,28)-18 [10]; 3-(22,28)-20 [10,12]; 3-(22,28)-22 [8,10,12,14]<br>3-(23,26)-17 [10]; 3-(23,26)-19 [10]; 3-(23,26)-21 [8,10,12]; 3-(23,26)-23 [8,10,12]<br>3-(24,24)-18 [10]; 3-(24,24)-20 [8,10]; 3-(24,24)-22 [8,10,12]; 3-(24,24)-24 [6,8,10,12]<br>3-(25,22)-19 [8,10]; 3-(25,22)-21 [6,8,10]<br>3-(26,20)-18 [8]; 3-(26,20)-20 [6,8]<br>3-(28,16)-16 [6]<br>3-(36,0)-0 [0] | 1–2: Hermite [Z]<br>3: Hermite [L*∩QZ, Z]<br>4,6–12,14: Hermite [F, L*∩QF, Z]<br>5,13,15–16: Hermite [F, L*∩QF, L*∩QZ, Z]<br>27,29–33: Hermite [F, L*∩QF]<br>34–35: Hermite [F] |
| 5 | 4 | 5-(13,20)-13 [8]<br>5-(14,16)-14 [4,8]<br>5-(15,12)-11 [4] | 1: Hermite [Z]<br>2–5: Hermite [F, L*∩QF, Z]<br>6–12,16–17: Hermite [F, L*∩QF]<br>18: structure (D) |
| 7 | – | 7-(10,12)-9 [5]; 7-(10,12)-10 [4,6]<br>7-(11,6)-6 [3]<br>7-(12,0)-0 [0] | 1: Hermite [Z]<br>2–3: Hermite [F, L*∩QF, Z]<br>4–9: Hermite [F, L*∩QF] |
| 11 | 10 | **none** | 1–6: Hermite [F, L*∩QF]<br>7: structure (B,C) |
| 13 | 12 | **none** | 1–4: Hermite [F, L*∩QF]<br>5: Hermite [F]<br>6: structure (C) |
| 17 | 16 | **none** | 1–2: Hermite [F, L*∩QF]<br>3: Hermite [F]<br>4: structure (B,C) |
| 19 | 3 | **none** | 1–3: Hermite [F, L*∩QF]<br>4: structure (C) |
| 23 | 22 | **none** | 1–2: Hermite [F, L*∩QF]<br>3: Hermite [L*∩QF] |
| 29 | 7 | **none** | 1–2: Hermite [F, L*∩QF] |
| 31 | 15 | **none** | 1: Hermite [L*∩QF]<br>2: structure (B,C) |
| 37 | 9 | **none** | 1: Hermite [F, L*∩QF]<br>2: structure (C) |
| 41 | 40 | **none** | 1: Hermite [L*∩QF] |
| 43 | 6 | **none** | 1: Hermite [F, L*∩QF] |
| 47 | 23 | **none** | 1: structure (B,C) |
| 53 | 26 | **none** | 1: Hermite [F] |
| 59 | 29 | **none** | 1: structure (B,C) |
| 61 | 60 | **none** | 1: structure (B,C) |
| 67 | 66 | **none** | 1: structure (B,C) |
| 71 | 70 | **none** | 1: structure (B,C) |
| 73 | 24 | **none** | 1: structure (B) |

Hermite tests are floating-point comparisons of logarithms.  Smallest margin of a failed inequality in any table: 3.1e-06 (rank 42, Levenshtein; the next ones, 7e-6, are in rank 25, where the 1e-5 added to the Cohn–Elkies value changes log γ by 5e-7).  141 comparisons are equalities up to rounding; all of them are in rank 8 or 24, where γ is exact (equality: E₈, Leech), and they are treated as allowed.

## Summary of the tables

* **No prime q ≥ 11 divides |Aut(L)|** for (34; 18, 20) and for the p = 7 target (28; 18, 28); for (32; 18, 20) only q = 13,
  for (36; 20, 20) only q = 19, in both cases acting fixed-point-freely (13-(6,0)-0, resp. 19-(4,0)-0).  In particular
  **no type with Hermitian rank n_q ≤ 2 survives**: 73-(1,0)-0 by parity (B); 37-(2,0)-0 by C (k = 32, 34: 36 ∤ k) and by the
  norm residue symbol D (k = 36: one inert prime with a = 1); 37-(1,36)-1, 41 ≤ q ≤ 71 with n_q = 1 by Hermite or B, C.
* q = 7: only 7-(10,12)-10 (and -8 for k = 36), and 7-(12,0)-0 for k = 36.  For the p = 5 targets, q = 5: 5-(n_5, 72 − 4n_5)-s with
  12 ≤ n_5 ≤ 16 and 5-(18,0)-0.  In type 5-(12,24)-12 the lattice L* ∩ ℚF has rank 24, determinant 1 and minimum ≥ 4, so it is the Leech
  lattice (equality in γ₂₄ = 4; Cohn–Kumar), and F is a sublattice of index 5^12 of it containing 5Λ₂₄ (F = √5·Λ₂₄ if k = 36).
  q = 3: 17 ≤ n_3 ≤ 28 for k = 32, 34 and n_3 ∈ {18, …, 26, 28} for k = 36, with large fixed lattice, and 3-(36,0)-0 for
  k = 32, 36 only.  q = 2: 27 ≤ n_2 ≤ 45 (28 ≤ n_2 ≤ 44 for k = 36), and σ = −1.
* All exclusions in the tables are proved (Lemmas A–E, H, T; Hermite constants from the literature).  Nothing was excluded
  heuristically.  The theta test T never decided a case on its own for the targets; it confirms C and D (gcd table below).

## Hermitian genera and masses

Checks of the mass routine (all exact, asserted in the script): the L-values in Nebe's Lemmas 2.4, 2.5 (conductors 21, 28, 25); h⁻(m) = h(ℚ(ζ_m)) for the ten fields of Nebe's table in §4; mass(ℤ[ζ₁₃], rank 2) = 1/312 + 1/676 (Leech, 13A, and N(A₁₂²)); mass(ℤ[ζ₇], rank 4) = 79/1728720 = 1/35280 + 1/57624 (Leech, 7A, and N(A₆⁴)); mass(ℤ[ζ₅], 2) = 1/600 and mass(ℤ[ζ₃], 4) = 1/155520 (E₈).

#### Hermitian genera over ℤ[ζ_q], q prime, for the surviving fixed-point-free types (n_1 = 0, q ≥ 7)

| target | type | primes of ℚ(ζ_q) over p | patterns (a_P) | standard mass | smallest local factor at p | log10 of the smallest mass |
|---|---|---|---|---|---|---|
| (32; 18, 20) | 13-(6,0)-0 | f = 4, 3 inert over ℚ(ζ_q)⁺ | 36 | 10^35.6 | 10^11.2 | 46.8 |
| (36; 20, 20) | 7-(12,0)-0 | f = 6, 1 inert over ℚ(ζ_q)⁺ | 1 | 10^69.4 | 10^75.5 | 144.9 |
| (36; 20, 20) | 19-(4,0)-0 | f = 9, 1 conjugate pairs | 1 | 10^23.7 | 10^25.2 | 48.9 |

#### Rank 1 and rank 2 over ℤ[ζ_m], m composite (σ of order m with minimal polynomial Φ_m)

Necessary: every prime q | m has a surviving fixed-point-free type, and lcm(2, m) divides every theta coefficient (⟨−σ⟩ acts freely on L∖0).

| target | gcd of theta coefficients | m with φ(m) = 72 (ideal lattices) | m with φ(m) = 36 (rank 2) |
|---|---|---|---|
| (34; 18, 20) | 20 = [2, 2; 5, 1] | none | none |
| (32; 18, 20) | 3120 = [2, 4; 3, 1; 5, 1; 13, 1] | none | none |
| (36; 20, 20) | 143640 = [2, 3; 3, 3; 5, 1; 7, 1; 19, 1] | 95, 135, 152, 216, 228, 252 | 57, 63, 76, 108 |

#### Ideal lattices for the target (36; 20, 20)

| m | 5 in ℚ(ζ_m) | ideals 𝔞 = αJJ̄𝔇 with 𝔞 = 𝔞̄ ∣ 5, N𝔞 = 5^36 | h(K), |Cl⁺(K)|, |U⁺/N| (Nebe) | lattices ≈ #𝔞·|Cl⁺|·|U⁺/N|/72 |
|---|---|---|---|---|
| 95 | 5 = (𝔓𝔓̄)⁴, f = 9 | 1: 𝔞 = (1−ζ₅)^2;  L = (1−σ^19)M, M even unimodular ideal lattice; L is 5-modular | 107692, 53846, 2 | 1496 |
| 135 | 5 = (𝔓)⁴, f = 18 | 1: 𝔞 = (1−ζ₅)^2;  L = (1−σ^27)M, M even unimodular ideal lattice; L is 5-modular | 75961, 75961, 1 | 1055 |
| 152 | unramified, f = 18, 2 conjugate pairs 𝔭, 𝔭̄ | 2: 𝔞 = product of 1 pair(s) 𝔭𝔭̄;  L = 𝔮M, M even unimodular ideal lattice, 𝔮𝔮̄ = 𝔞 | 1666737, 1666737, 1 | 46298 |
| 216 | unramified, f = 18, 2 conjugate pairs 𝔭, 𝔭̄ | 2: 𝔞 = product of 1 pair(s) 𝔭𝔭̄;  L = 𝔮M, M even unimodular ideal lattice, 𝔮𝔮̄ = 𝔞 | 1714617, 1714617, 1 | 47628 |
| 228 | unramified, f = 18, 2 conjugate pairs 𝔭, 𝔭̄ | 2: 𝔞 = product of 1 pair(s) 𝔭𝔭̄;  L = 𝔮M, M even unimodular ideal lattice, 𝔮𝔮̄ = 𝔞 | 238203, 238203, 1 | 6617 |
| 252 | unramified, f = 6, 6 conjugate pairs 𝔭, 𝔭̄ | 20: 𝔞 = product of 3 pair(s) 𝔭𝔭̄;  L = 𝔮M, M even unimodular ideal lattice, 𝔮𝔮̄ = 𝔞 | 71344, 17836, 4 | 19818 |

Total ≈ 122912 lattices of rank 72.

#### Rank 2 over ℤ[ζ_m], φ(m) = 36, for the target (36; 20, 20)

| m | 5 in ℚ(ζ_m) | standard mass | patterns (a_P): number, local factors | smallest mass | lattices ≥ mass·lcm(2,m) |
|---|---|---|---|---|---|
| 57 | f = 18, 1 conjugate pairs (norm 5^18) | 10^9.21 | 1; factors 10^12.6 | 10^21.8 | 10^23.9 |
| 63 | f = 6, 6 inert primes of K⁺ (norm 5^3) | 10^8.35 | 141; factors 1, 15376, 10^8.4, 10^12.6 | 10^8.4 | 10^10.5 |
| 76 | f = 9, 2 conjugate pairs (norm 5^9) | 10^11.40 | 3; factors 1, 10^12.6 | 10^11.4 | 10^13.3 |
| 108 | f = 18, 1 conjugate pairs (norm 5^18) | 10^10.90 | 1; factors 10^12.6 | 10^23.5 | 10^25.5 |

p = 7, (28; 18, 28): fixed-point-free types survive only for q = 2, 3, 7.  The fields with φ(m) = 72 and m | 2^a 3^b 7^c are ℚ(ζ216) (7 has f = 18, two conjugate pairs: k ∈ {0, 36, 72}) and ℚ(ζ252) (7 = (𝔓𝔓̄)^6, f = 6: 12 | k): k = 28 is impossible, so this target is not an ideal lattice either.

## Shortlist of enumerations

1. **Rank ≤ 2 over ℤ[ζ_q], q prime: nothing to enumerate** (no type survives; proved).
2. **Fixed-point-free types of prime order q ≥ 7** (13-(6,0)-0 for (32; 18, 20); 19-(4,0)-0 and 7-(12,0)-0 for (36; 20, 20)):
   the genus is fixed by the pattern (a_𝔭) of Lemma C; masses ≥ 10^46.  Infeasible.  The standard masses are exact
   (rational L-values); the local factor 1 at the ramified prime is verified by complete genera for n_q = 2 (q = 13) and
   n_q = 4 (q = 7) and is the Gan–Hanke–Yu value for the parahoric with reductive quotient Sp_n; for n_q ≥ 6 it is not
   checked independently here.  Local factors at p: Gaussian binomials (split pair) resp. their unitary analogues (inert).
3. **Rank 2 over ℤ[ζ_m], φ(m) = 36** (only for (36; 20, 20); m = 57, 63, 76, 108): masses ≥ 10^8.4, i.e. ≥ 10^10 lattices
   of rank 72.  Infeasible on 4 cores.
4. **Ideal lattices (rank 1 over ℤ[ζ_m], φ(m) = 72): only for (36; 20, 20), m ∈ {95, 135, 152, 216, 228, 252}**; the
   targets (34; 18, 20), (32; 18, 20) and p = 7 (28; 18, 28) are not ideal lattices over any cyclotomic field (proved:
   gcd of the theta coefficients, resp. Lemma C for p = 7).  With (J, α) an ideal lattice, L*/L ≅ O/𝔞, 𝔞 = αJJ̄𝔇:
   * m = 95, 135 (5 ramified): 𝔞 = (1 − ζ₅)² is forced, L = (1 − σ^(m/5))M ≅ (J, b_(α₀β)) with M = (J, b_(α₀)) an even
     unimodular ideal lattice and β = 2 − ζ₅ − ζ₅⁻¹; such L is automatically 5-modular (L*(5) = (J, b_(α₀βε^(±2))), ε a unit
     of ℚ(√5)), so a hit would be an extremal 5-modular lattice of rank 72.  About 1500 and 1050 lattices.
   * m = 152, 216, 228 (5 unramified, two conjugate pairs of primes of norm 5^18): L = 𝔭M, M even unimodular ideal lattice.
     About 46000, 48000, 6600 lattices.  m = 252 (six pairs of norm 5^6): L = 𝔭₁𝔭₂𝔭₃M, 20 choices of 𝔞; about 20000 lattices.
   These are exactly the six of Nebe's ten fields (§4 of her paper) with lcm(2, m) dividing the gcd 143640 of the theta
   coefficients; her unimodular ideal lattices M are the input.  In total about 1.2·10^5 lattices of rank 72 and determinant
   5^36 (Gaussian heuristic: minimum about 10), each to be killed by one vector of norm < 20: feasible as lattice reduction.
   The bottleneck is the explicit class group of a field of degree 72 (Nebe used Magma; PARI's bnfinit was not tried here).
   The counts are estimates (#𝔞·|Cl⁺|·|U⁺/N|/72 with Nebe's class group data); the lists of fields and of 𝔞 are proved.
   Order of attack: 135 and 95 first (smallest, and 5-modular), then 228, 252, 152, 216.

