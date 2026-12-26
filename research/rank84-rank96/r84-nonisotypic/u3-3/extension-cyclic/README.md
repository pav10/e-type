# Mod-3 factors on the 31 mixed U3(3).2 rows: outer involution and cyclic 2-subgroups

Input: the 31 rows and their 269 radical composition vectors from `../extension/restriction-results.json`.
Result: **no row and no radical vector is excluded** by the tests below.

1. `python3 outer_theta.py` (about 5 min).  The outer involution 2b: ranks of its eigenlattices from the ordinary
   character, 3-exponent from the Brauer character of the radical vector, then the general level-12 involution theta
   test of `../lattice-tests/quaternion_theta.py` (`possibilities(rank, a, s)` without the quaternion conditions) on both
   eigenlattices with a common 2-exponent s.  269 -> 269.  No element of U3(3).2 squares to 2b, so no free quaternion or
   cyclic action is available to sharpen the test.
2. `python3 cyclic_test.py` (seconds; `eigen.g` -> `eigen.log` gives the eigenvalue multiplicities).  For x in the
   classes 2a, 4a, 4b, 8a, 2b, 4c, 8b and each cyclotomic part X_d = L cap V_d: det X_d = 2^(s_d) 3^(a_d) with a_d read
   off the radical vector, Hermite lower bound on s_d (for L and for sqrt(3) L#), upper bound from the denominator of
   the idempotent, and the chain relations through the fixed lattice of the inner involution with the saved gluing
   exponents.  269 -> 269.  The closest cases: rows 22, 25, 29, 31, 32 (class 4b) and 228 (class 4a) have a radical
   vector for which the (-1)-part, of rank 16 with 3-exponent 4 or 12, would need discriminant (Z/4)^16 exactly, i.e. a
   rank-16 lattice of Hermite invariant 3.039 (Blichfeldt allows 3.153; the best known is 2.828).  Those rows have
   other radical vectors with slack, so they stay.
3. All nine 3-modular irreducibles of U3(3).2 have Frobenius-Schur indicator +, so the discriminant form gives no
   parity condition on the multiplicities.

These are necessary conditions on characters and factors only; no lattice was built.
