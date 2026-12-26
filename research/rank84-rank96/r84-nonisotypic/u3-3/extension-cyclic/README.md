# Mod-3 factors on the 31 mixed U3(3).2 rows: outer involution and cyclic 2-subgroups

Input: the 31 rows and their 269 radical composition vectors from `../extension/restriction-results.json`.
Result: with Blichfeldt's bound nothing is excluded; with the Cohn-Elkies bounds **row 228 is excluded** and the radical
vectors drop from 269 to 253.  30 mixed rows remain (plus the 5 isotypic-over-base rows).

1. `python3 outer_theta.py` (about 5 min).  The outer involution 2b: ranks of its eigenlattices from the ordinary
   character, 3-exponent from the Brauer character of the radical vector, then the general level-12 involution theta
   test of `../lattice-tests/quaternion_theta.py` (`possibilities(rank, a, s)` without the quaternion conditions) on both
   eigenlattices with a common 2-exponent s.  269 -> 269.  No element of U3(3).2 squares to 2b, so no free quaternion or
   cyclic action is available to sharpen the test.
2. `python3 cyclic_test.py` (seconds; `eigen.g` -> `eigen.log` gives the eigenvalue multiplicities).  For x in the
   classes 2a, 4a, 4b, 8a, 2b, 4c, 8b and each cyclotomic part X_d = L cap V_d: det X_d = 2^(s_d) 3^(a_d) with a_d read
   off the radical vector, Hermite lower bound on s_d (for L and for sqrt(3) L#, which have the same 2-exponent because
   L is 2-unimodular), upper bound from the denominator of the idempotent, and the chain relations through the fixed
   lattice of the inner involution with the saved gluing exponents.
   Hermite constants: exact (n <= 8, 24), Cohn-Elkies, "New upper bounds on sphere packings I" (arXiv math/0110009),
   Table 3, printed value + 1e-5 (9 <= n <= 36; checked against the arXiv PDF: n = 16 gives 0.10738), Blichfeldt beyond.
   `--blichfeldt` reruns with Blichfeldt only (269 -> 269).  With Cohn-Elkies: **269 -> 253, row 228 excluded**.
   *Row 228* (U3(3).2 character chi_15 + chi_8 + chi_9, base row 42): for x in 4a the (-1)-part has rank 16 and the two
   radical vectors give a = 12 and a = 4 (checked directly in GAP).  Minimum 16 for X and for sqrt(3)(L# cap V) needs
   2^s 3^4 >= (16/gamma_16)^16, i.e. s >= 32.098 with gamma_16 <= 4 (0.10739)^(1/8) = 3.0264, while 4 e in Z[x] gives
   s <= 32.  (Equivalently: X/4 would be a rank-16 lattice of minimum 4 and determinant 81, centre density 1/9 > 0.10739.)
   The same part kills 16 radical vectors of rows 22, 25, 29, 31, 32 (class 4b) and the other vector of row 228.
   Every surviving row keeps a vector with at least 4 bits of slack in every part, so this test is exhausted.
   *Independent theta check* (`theta_even16.py`): an even 3-elementary lattice Y of rank 16 and determinant 3^4 has
   N1 = 48 + 9 M1 (N1, M1 = numbers of norm-2 vectors of Y and of sqrt(3) Y#; checked on E6+E6+A2+A2), so X/4 cannot be
   even.  If X/4 is odd with 2-adic oddity 0, its two even neighbours would each need >= 48 norm-2 shadow vectors, but
   norm-2 vectors s, s' in different shadow cosets have s +- s' odd of norm >= 5, impossible.  Only the odd case with
   oddity 4 relies on Cohn-Elkies alone.
3. All nine 3-modular irreducibles of U3(3).2 have Frobenius-Schur indicator +, so the discriminant form gives no
   parity condition on the multiplicities.

These are necessary conditions on characters and factors only; no lattice was built.
