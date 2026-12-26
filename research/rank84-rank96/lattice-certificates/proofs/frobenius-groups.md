# Two normalizer exclusions for extremal lattices

Here Cₚ:Cₕ denotes the split semidirect product with faithful action of Cₕ on Cₚ. Norm means squared length. All lattices are positive definite.

* An even 3-modular lattice of rank 84 and minimum 16 cannot contain C₄₃:C₂₁ in its automorphism group.
* An even unimodular lattice of rank 96 and minimum 10 cannot contain C₁₇:C₁₆ in its automorphism group.

These are exclusions of specified actions. They allow smaller normalizers and do not imply nonexistence of the target lattices. The finite parts have short witnesses checked by the ordinary Python scripts check_43.py and check_17.py. The following argument explains why the cases they check suffice.

## Descent and the ramified prime

Let σ generate Cₚ and let H = Cₕ. In rank 84 for p = 43 the element σ must act without fixed vectors by the fixed-space argument in fixed-spaces.md. In rank 96 for p = 17 use Nebe, “Automorphisms of extremal unimodular lattices in dimension 72”, Theorem 3.8 (the dimension 96 result). Alternatively write f = 96 − 16r for the fixed dimension with 1 ≤ r ≤ 6. The determinants of both the fixed and moving lattices divide 17^r by the prime-order projection argument. Apply Blichfeldt’s bound on the smaller space, using the Cohn–Elkies bound in dimension 16 (center density at most 0.10739). The inequalities in check_17_bound.py exclude f > 0.

Write K = ℚ(ζₚ), R = ℤ[ζₚ], E = Kᴴ, O its ring of integers and π = 1 − ζₚ. The rank over K is m = 2 or 6 respectively. Multiplication by ζₚ represents σ. Thus L is an R-module and H acts semilinearly on V = ℚL. Galois descent gives V = K ⊗_E W with W = Vᴴ. The polar form is the trace of a positive definite Hermitian form on V. Indeed the adjoint of multiplication by ζₚ is multiplication by its inverse, and the trace pairing is nondegenerate. By uniqueness and H-invariance, in an E-basis of W the Hermitian matrix has entries in E. We specify the rational trace scaling in each case below.

Let M = Lᴴ. At every rational prime different from p the extension R/O is unramified, and L there is R ⊗_O M. This is finite étale descent, including primes dividing h. Explicitly, locally the Galois map R ⊗_O R → ∏_{s∈H} R, sending a ⊗ b to (a s(b))_s, is an isomorphism. Write the indicator of the identity as a sum of such images. Then x = ∑ᵢ aᵢ ∑_{s∈H} s(bᵢ x) lies in the R-span of the invariants. Injectivity follows by rational descent and torsion freeness.

At p there is an O-local basis u₁,…,uₘ of M such that

    Lₚ = ⊕ᵢ π^(−vᵢ) Rₚ uᵢ,                  0 ≤ vᵢ < h.

To see this, a generator τ of H acts on π modulo π² by a primitive h-th root of unity in the residue field. Lift that root to ξ in ℤₚ. The projection ∑ⱼ ξ^(−j) τʲ(π) / h is a uniformizer t with τ(t) = ξt. The h idempotents of H decompose Lₚ as ⊕_{j=0}^{h−1} tʲ Mⱼ with M₀ = Mₚ. Multiplication by t gives M₀ ⊂ M₁ ⊂ … ⊂ M_{h−1} ⊂ t^(−h) M₀, allowing equalities. Choose a basis adapted to this flag modulo the uniformizer tʰ of O. Each coordinate then has the displayed form.

## Rank 84, p = 43 and h = 21

Here E = ℚ(√−43), θ = √−43 and O = ℤ[η], η = (1+θ)/2. The class number is one. Minkowski's bound is 2√43/π < 5, and 2 and 3 are inert, so the only nontrivial ideal to consider at these norms is the principal ideal (2).

Use the form Tr_{K/ℚ}(x* B y)/43, with star denoting conjugate transpose. In a global O-basis of M the determinant of B is a positive rational number. Away from 43, the different is a unit and L descends integrally. Thus B is integral there and 42 ord_q(det B) = ord_q(det L) for every q ≠ 43. This uses the determinant of the Hermitian trace form, or the determinant of the multiplication operator on K². In particular the part of det B away from 43 is 3.

At 43 the different is (π⁴¹), and (43) = (π⁴²). Trace integrality on the R-lattice is therefore equivalent to all values x* B y lying in πR locally. In the adapted basis u,v of M write i ≤ j for the two exponents vᵢ. The valuation at 43 of det L is

    −2 + 42 ord₄₃(det B) − 2(i+j) = 0.

Here −2 comes from the different and the trace denominator in two K-coordinates. Since 0 ≤ i+j ≤ 40, this forces det B = 43·3 and i+j = 20. In M all Hermitian inner products are divisible by θ locally, since they have positive π-valuation and belong to E. Diagonal entries belong to ℤ₄₃ and are divisible by 43.

Enlarge M at 43 to the O-lattice with basis u, v/θ, unchanged elsewhere. This global lattice M' exists by taking the inverse image of the corresponding line in θ⁻¹ M/M. Its Hermitian form is integral and has determinant 3, and M' is free. Locally the two powers of π for L in this basis are −i and 1+i, with 0 ≤ i ≤ 10. Thus the line spanned by u in M'/θM' determines L once i is fixed. Indeed 1+2i ≤ 21 = ord_π(θ), so changing a lift of the line does not change π^(−i) R u + π^(1+i) R M'. The line is isotropic for the reduction of B because the norm of u is divisible by 43.

To list the possible B, choose a shortest vector in M'. It is primitive and can be completed to an O-basis. The ordinary trace form on M' has rank four and determinant 43²·3². With γ₄ = √2 its shortest Hermitian norm a is at most √(3·43/2), hence at most 8. Write

    B = [ a          b+tη ]
        [ b+tη̄        c  ],          ac = 3 + b² + bt + 11t².

Changing the second basis vector allows b,t to be chosen modulo a. The 40 integral possibilities are checked with short vectors eliminating a nonminimal first entry or explicit unimodular changes of basis, allowing conjugation. Conjugation extends to K and sends (π) to itself. The resulting five matrices are specified by (a,b,t,c) in binary43.json. The trace checks use conjugated coordinates in the two-dimensional form. This common change does not affect equivalence.

For all five representatives c is nonzero modulo 43. The two isotropic lines have form (1,x) with a + (2b+t)x + cx² = 0 modulo 43. For each of the five matrices, eleven exponents and two lines the certificate in vectors43.json gives an explicit vector (u,y)/43 with u,y in the power basis of R. Membership reduces to

    π^(42−i) divides u,            π^(43+i) divides y−x u.

Powers up to 42 are checked by a binomial expansion at 1 modulo 43, since Φ₄₃(X) ≡ (X−1)⁴² modulo 43. Higher powers use (π⁴²) = (43). The norm uses η = 1 + ∑_{k nonzero square mod 43} ζ₄₃^k, a choice of sign of the quadratic Gauss sum, and Tr(ζ₄₃^k) = 43 [43 divides k] − 1. Every vector has norm between 2 and 14 inclusive. The 110 cases are a covering list and may include isometric lattices.

## Rank 96, p = 17 and h = 16

Here E = ℚ. Use Tr_{K/ℚ}(x* B y) with B a rational symmetric matrix in a ℤ-basis of M. It is integral unimodular away from 17. At 17 the different is (π¹⁵). In the adapted local basis the pairing matrix after multiplying by a generator of the different has entries of valuation

    15 − vᵢ − vⱼ + 16 ord₁₇(Bᵢⱼ).

They are nonnegative and the matrix reduces to an invertible matrix modulo π by unimodularity of L. Thus B is integral, and the only entries possibly nonzero after that reduction have vᵢ+vⱼ = 15 and ord₁₇(Bᵢⱼ) = 0. There is a matching with these sums, so the multiplicities of complementary v-values agree. The matrix B itself reduces to an invertible matrix, since entries with vᵢ+vⱼ > 15 vanish and the blocks with sum 15 are invertible. Therefore B is a positive definite integral unimodular rank-six lattice. This is ℤ⁶ with the dot product, by repeatedly splitting off unit vectors using γ_d < 2 for d ≤ 6. Use these global coordinates from now on.

For 1 ≤ t ≤ 15 let C_t be the span in 𝔽₁₇⁶ of the adapted basis vectors with 16−vᵢ ≤ t, reduced modulo 17. These spaces form an increasing flag. We have

    C_{16−t} = C_t^⊥,               C₈ = C₈^⊥.

Indeed the two index conditions imply vᵢ+vⱼ ≥ 16, and the dimensions add to six by the matching.

Every element of L is expressible as ∑_{j=0}^{16} a(j) ζ₁₇^j / 17 with six-component integral columns. There is a unique choice with ∑ a(j) = 0. To see this, multiply L by 17. It lies in π R⁶, so the initial coefficient sums are divisible by 17. Subtract a common column, using ∑ ζ₁₇^j = 0. Membership in L for these centered coefficients is equivalent to

    D_t = ∑_{j=0}^{16} j^t a(j) ∈ C_t mod 17          for 1 ≤ t ≤ 15.

In fact, in the adapted basis 17L has powers π^(16−vᵢ). For each coordinate one tests vanishing of Taylor coefficients up to the prescribed power in 𝔽₁₇[X]/(X−1)¹⁶. Ordinary moments give the same conditions as the binomial coefficients by an invertible triangular transformation. Away from 17 there is no further condition. The squared length is ∑ⱼ a(j)·a(j) / 17 by taking traces.

### Restrict C₈

Put U = C₈. The preimage of U in ℤ⁶, scaled by 1/√17, is integral unimodular and hence isometric to ℤ⁶. Its unscaled orthogonal basis vectors have squared norm 17. If one of them, v, has only one odd entry, take a unit coordinate vector w in that position. Set X = (w+v)/2 and Y = (w−v)/2. Put a(j) equal to X on the nonzero squares and Y on the nonsquares and a(0) = −8w. The only possibly nonzero moment is D₈ = 8v. The squared length is

    (8(||X||² + ||Y||²) + 64 ||w||²) / 17 = 8.

Thus each row of the integral frame must have five odd entries, since their number is 1 modulo 4. The only pattern is one entry of magnitude 2, one of magnitude 3 and four of magnitude 1. The columns also form a norm-17 frame, and the rows are invertible modulo 2. There is exactly one even entry in each column, because each column needs at least one. It follows that each column also has one entry of magnitude 3.

Permute rows and coordinates and change signs to put 2 on the diagonal and make the first row (2,3,1,1,1,1). The script frames17.py tries all choices for each subsequent row and checks mutual orthogonality. There are 36 normalized frames. Simultaneously permuting rows and columns and restoring the signs and the first row gives two orbits. The action on ambient coordinates is by signed permutations. This reduction preserves the existence of witnesses for every flag.

### Verify all refinements

Write b for 4 or 2 and s for 1 or −1. With 3 a primitive root modulo 17, assign a(3^{i+j·16/b}) = s^j yᵢ for 0 ≤ i < 16/b and 0 ≤ j < b. Set a(0) by centering. For s = 1 only moments divisible by b can be nonzero. For s = −1 only indices congruent to b/2 modulo b can be nonzero. The script check_17.py expands every witness, directly tests **all** fifteen membership conditions, and checks the norm in the original lattice.

* Take b = 4, s = 1. Only A = C₄ ⊂ U needs to be chosen since C₁₂ is then determined. A three-dimensional space over 𝔽₁₇ has 1+307+307+1 subspaces. The checker confirms the 1,232 distinct cases for the two frames. The file C4-17.json exhibits 1,116 witnesses of norm 8. The 116 cases left have dim A equal to 1 or 2.
* Take b = 4, s = −1. For each remaining A choose B = C₂ ⊂ A and A ⊂ D = C₆ ⊂ U, allowing equalities. These are independent subspace choices in dimensions one and two, in some order. Thus each A gives 2·(1+18+1) = 40 cases. The checker confirms all 4,640 distinct extensions. C4minus-17.json eliminates 4,424 by vectors of norm 8.
* Take b = 2, s = 1. Every remaining choice of the even-indexed spaces is covered by C2short-17.json. There are 15 witnesses of norm 6 and 201 of norm 8. No odd-indexed space is needed.

All flags therefore yield length strictly less than 10. The calculations use only elementary arithmetic for verification, regardless of how the witnesses were discovered.
