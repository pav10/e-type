# Order 43 with a normalizing group of order 7

**Claim.** An even positive definite 3-modular lattice in dimension 84 with minimum 16 cannot admit the split group C₄₃:C₇ with faithful conjugation action. In fact the proof needs only determinant 3⁴² after one knows the order-43 element acts without fixed vectors. The larger split normalizer C₄₃:C₂₁ is covered as a special case.

## The fixed lattice

Write K = ℚ(ζ₄₃), R = ℤ[ζ₄₃], π = 1−ζ₄₃. Put H = ⟨4⟩ in (ℤ/43)ˣ, E = Kᴴ, and F = E⁺, of degrees six and three. Use the period basis

    ηᵢ = ∑_{t∈H} ζ₄₃^(3ⁱt),        i modulo 6.

Conjugation is shift by three. This is an integral basis since the 42 nontrivial 43rd roots are permuted as an integral basis of R. Similarly fᵢ = ηᵢ + ηᵢ₊₃ is a basis of the real field. The trace matrices for the Hermitian trace on E and the ordinary trace on F are 43I−7J and 43I−14J respectively, where J is all ones. These formulas follow by summing geometric series. Let P be the prime of E over 43. In the period basis one generator λ has coordinates (−3,1,1,3,−1,−1), with ρ = λλ̄ having real coordinates (−203,−123,−147). Their norms in E and F respectively are 43. Both fields have class number one, checked with certified PARI number fields in verify_e6.py. The three conjugates of a unit with one negative real embedding have independent signatures, so totally positive units of F are squares.

By the rank-84 fixed-space bound, the cyclic group of order 43 acts without fixed vectors. Apply the descent argument in frobenius-groups.md with h = 7. The H-invariants M are free of rank two over the integers of E. The form on K² is Tr_{K/ℚ}(x* B y)/43 for a positive definite Hermitian B over E. At 43 the lattice in a local basis of M has powers π^(−i), π^(−j), where 0 ≤ i ≤ j ≤ 6. Away from 43 it is the extension of M. Integrality of the trace against R forces B integral away from 43 and its entries in P at 43. Put d = ord_ρ(det B). The discriminant at 43 gives

    −2 + 14d − 2(i+j) = 0.

Here a uniformizer of F has K-valuation 14. Therefore d = 1 and i+j = 6. The prime 3 is inert in E, since 3 has order 42 modulo 43. The determinant condition at all other primes gives (det B) = (3ρ) as an ideal of F. A change of basis by a unit normalizes det B to 3ρ.

On M use the rescaled Gram form

    C(x,y) = Tr_{E/ℚ}(x* B y)/43.

Its determinant is 3⁶ because the discriminant of E has absolute value 43⁵ and the absolute norm of det B is 3⁶·43². The form is integral by the different at 43. It is even because diagonal Hermitian values lie in F, and their real field traces are divisible by 43. The actual fixed lattice has Gram form 7C. Thus C has minimum at least 4. Blichfeldt's bound gives minimum below 6, so it has minimum exactly 4.

## Possible primitive directions

Let x be a vector of C-norm 4. Its Hermitian norm a₀ lies in F, is totally positive, and has trace 86. In the real period basis write it as ∑ xᵢ fᵢ. We have

    ∑ xᵢ = −86,       Tr(a₀²) = 43 ∑ xᵢ² − 14·86² < 86².

The trace and square inequality together with positive norm are sufficient for positivity. Indeed two negative conjugates would make the positive conjugate exceed the trace. These small integer ranges give exactly 87 elements.

Write x = αy with y primitive. Its Hermitian norm a divides a₀ and is divisible by ρ. Moreover (a₀)/(a) is an ideal norm from E, so its exponent at every inert prime of F is even. For a rational prime other than 43 this inertness is equivalent to even order modulo 43, by the cyclotomic decomposition law. Generate all these divisors in the real field. A totally positive generator is unique up to square units, so rescaling y suffices. Simultaneous Galois rotation gives equivalent problems. There are 61 choices up to this equivalence. For nine of them the single ray O_E y already contains a vector of C-norm 2. This leaves the 52 axes used by the checker.

## The finite reduction

Complete y to an integral basis and again normalize the determinant using the second basis vector. Write the matrix as

    B = [ a   b ]        b = λ w,       c = ρ(3 + w w̄)/a.
        [ b̄   c ]

Adding multiples of y to the other basis vector reduces w modulo the ideal (a)/P. Since c must be divisible by ρ the precise condition is

    w w̄ ≡ −3 mod a in O_F.

Here the norm congruence is unchanged by shifting w by (a)/P, including at P since the trace of a multiple of P is divisible by ρ. The certificate lists each accepted w in the rectangular residue system given by the diagonal of the column Hermite normal form of (a)/P. The number of solutions is independently obtained by the following local counts. Write e for a prime exponent in (a) and q for the size of its residue field in F.

* At 43 the modulus on w is P^(2e−1). The norm on these units has image the units modulo ρ^e with square residue. Indeed reducing gives squares, and every such unit has a square root by Hensel lifting. Since −3 is a square mod 43, the count is 2·43^(e−1).
* At the inert prime over 3 the count is 1 if e = 1, and 0 otherwise, by norm valuation.
* At other primes the count is (q−1)q^(e−1) for split primes and (q+1)q^(e−1) for inert primes, by the product map and the norm in the unramified quadratic extension.

Across the 52 axes this gives 32,756 distinct residues, all checked. For 30,864 of them the certificate contains an explicit vector of C-norm 2. For every remaining case it contains a unimodular 12 by 12 isometry to one of two specified models, with a possible Galois twist. The checker verifies that the isometry intertwines multiplication by ηᵢ with multiplication by η₀. This suffices since ηᵢ generates E over ℚ. Such an isometry preserves the Hermitian form up to the same twist by nondegeneracy of the trace. Extending the field automorphism to K transports the whole lattice and its ramified prime data. The two models account for 1,424 and 468 cases respectively.

## All extensions

For i = 3 there is one possibility, π⁻³ R M. For i = 0,1,2 take one of the 44 lines in M/P M and lift a spanning vector to v. The lattice is

    π^(−i) R M + π^(i−6) R v.

Changing a lift by P M leaves this expression unchanged since the K-valuation of P is seven. This is the local description at 43 and gives R M away from 43. It therefore covers every possible extension, whether or not different extensions are isometric.

The file e6/flags.json gives two sets of 133 vectors, with coordinates in the usual power basis of K and common denominator 43. A line has representative (1,t) or the representative (0,1) encoded by 43. For the first kind the two tests on z = (x,y) are

    π^(6−i) x ∈ R,              π^i (y−t x) ∈ R.

Exchange x and y for the line at infinity. The verifier checks these tests directly and computes the exact trace norm. The two lists together give 5 vectors of norm 8, 2 of norm 10, 34 of norm 12 and 225 of norm 14. These are witnesses and need not be shortest. Every extension fails the required minimum.
