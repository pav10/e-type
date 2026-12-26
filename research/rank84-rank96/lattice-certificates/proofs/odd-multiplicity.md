# Rank 96 with nonzero fixed spaces at 13 and 19

Together with thirteen.md, this excludes **both split groups C₁₃:C₁₂ and C₁₉:C₁₈** with faithful action on the cyclic normal subgroup. The calculation in this note covers the cases with fixed vectors for the subgroup of prime order. The certificate is checked by verify_odd.py using Python and NumPy.

## Discriminant and descent

Let L be positive definite, even and unimodular of rank 96 with minimum 10, and let σ have order p, where p is 13 or 19. Let F and N be the integral fixed and moving sublattices. They are perpendicular primitive complements. Their discriminant groups are anti-isometric via the unimodular gluing. The action of σ on N*/N is trivial because its action on F*/F is trivial. Consequently (1−σ)N* ⊂ N, and both discriminants are elementary of common order p^s with s ≤ m, where m is the multiplicity of the cyclotomic polynomial and rank N = (p−1)m. Here we used det(1−σ|N) = p^m. Also s ≡ m mod 2, as the discriminant of the trace-Hermitian space is the m-th power of the cyclotomic discriminant times a rational square.

For nonzero F, apply the Hermite bound to the smaller of these two lattices. The only cases left are

| p | m | rank F | s |
|---|---:|---:|---:|
| 13 | 7 | 12 | 7 |
| 19 | 5 | 6 | 5 |

The arithmetic is in prime_type in the checker. At 19 the fixed-point-free case cannot occur by dimension.

Suppose τ has order e = p−1 and acts by a primitive root on σ. Apply the descent of frobenius-groups.md to N. Since s = m there is equality (1−σ)N* = N. In the local basis with powers π^(−vᵢ), 0 ≤ vᵢ < e, π = 1−ζₚ, the rational symmetric matrix B in the trace pairing now satisfies

    p−2 − vᵢ − vⱼ + e ordₚ(Bᵢⱼ) ≥ 1.

After division by one power of π the corresponding local matrix is invertible. Indeed the trace different has valuation p−2, and the dual differs by exactly π⁻¹. All entries of B are integral. Equality in the display requires vᵢ+vⱼ = e−2 and Bᵢⱼ a unit, since vᵢ+vⱼ ≤ 2e−2. There is a matching of all indices with this sum. As in the unimodular case the integral matrix B has invertible reduction. It is unimodular at all other primes by étale descent. Since m ≤ 7, B is the identity in an integral basis.

Set jᵢ = 1+vᵢ. Their multiplicities aⱼ satisfy aⱼ = a_{e−j}, and 1 ≤ j ≤ e−1. Put h=e/2. Record just the list I of jᵢ strictly below h, with multiplicity. Fill in the reflected list and m−2|I| copies of h to recover the whole multiset.

The discriminant action of τ is given by the exponents −jᵢ modulo e. In fact N*/N = π⁻¹ N/N has the displayed local basis with its powers decreased once more. Identifying this action with the one on F*/F shows why the fixed part restricts the list I.

## Restrictions from the fixed lattice

Let u_d count Φ_d in the rational action on F, for d dividing e. These integers satisfy ∑ u_d φ(d) = rank F and

    u_d ≥ max{aⱼ : e/gcd(j,e) = d}.

Indeed F*/F is a submodule of F/pF via multiplication by p, and the cyclic action is semisimple modulo p. For any nonempty proper subset S of the orders with u_d > 0 let F_S be the integral intersection with their rational components. It has rank r and its p-part of the determinant is p^k with

    r = ∑_{d∈S} u_d φ(d),       k = ∑_{e/gcd(j,e)∈S} aⱼ .

This follows from integral splitting at p because p is prime to e. Away from p the fixed lattice is unimodular. Therefore

    det F_S ≤ p^k ∏_{d∈S, b∉S} |Res(Φ_d,Φ_b)|^min(u_d,u_b).

Here is one justification of the index bound. At a prime ℓ other than p the quotient X = F/(F_S ⊕ F_{Sᶜ}) embeds by each projection in the corresponding rational space modulo its lattice. Its order locally equals the determinant contribution to either primitive orthogonal summand. Filter X on the first side by successively including rational components of orders d. The d-th factor is a subquotient of two lattices in the pure d-component, hence a quotient of a module of rank u_d over the local cyclotomic integers. This ring is a product of discrete valuation rings because ℤ[ζ_d] is maximal. Use the second projection to give a second filtration in the same way. Intersecting the two filtrations and passing to their common refinement gives factors indexed by d,b, each a subquotient on both sides. The factor is killed by Φ_b on the d-side, so its order is bounded by the ℓ-part of the resultant raised to u_d. The reverse bound uses u_b. Multiplying the smaller bounds proves the inequality.

Use the exact Hermite constants for ranks 1 through 8 and Blichfeldt's bound in larger ranks. Reject a choice of the u_d whenever the bound forces a vector below 10 in any F_S. The small rational calculation is repeated by expressions and shapes in verify_odd.py, using π > 3.14159 for the real constant in Blichfeldt's bound. It leaves

| p | lists I |
|---|---|
| 13 | (), (2,2), (3,3), (1,2,3), (1,3,4), (2,2,2), (2,2,4), (2,3,5), (3,4,5) |
| 19 | (), (3), (6), (3,3) |

## Moving lattice flags

For 1 ≤ t ≤ e let C_t be the span of the local basis elements with e−vᵢ ≤ t modulo p. This time

    C_t^⊥ = C_{p−t},         dim C_t = #{jᵢ < t}.

Indeed the paired thresholds sum to e+2, and the zero blocks in B modulo p give the perpendicularity. In particular C₁ = 0 and U = C_h is a totally singular |I|-space for the ordinary dot product. Once the spaces at indices 1 through h are given, the rest follow. As before the lattice is described by centered m-component integral coefficient columns a(j), with D_t = ∑ j^t a(j) in C_t mod p for t = 1,…,e−1. Their norm is ∑ ||a(j)||² / p.

At 19, C_t for t ≤ 9 is either zero or U, with the change determined by I. Every projective line has a representative found by multiplying by scalars, taking the absolute residues and sorting. There are 12 singular line types. For a singular plane choose a line of least such type among its 20 lines and normalize it. The checker enumerates every singular extension via the orthogonal quotient and tests that every plane satisfying the least-line requirement is present. This gives 60 cases. Including the zero space and the two possibilities for each of 12 lines gives a covering list of 85 cases, each with a short vector.

At 13, signed permutations acting on the seven coordinates give 1, 27, 344 and 41 cases in dimensions zero through three. Each further dimension is covered by taking all singular lines in U^⊥/U for the preceding dimension. To verify equivalence, choose independent columns of a row generator matrix, normalize them to the standard basis allowing sign choices, replace every resulting column by its smaller signed encoding, and sort. A common encoding gives an actual equivalence by signed coordinate permutation. The checker confirms these counts and coverage.

The witness format is the same orbit convention as for the free case in thirteen.md, with generator 2 modulo p. The checker recomputes every column, norm and required moment directly. For the nine lists at 13 the following cases suffice.

* For (), (2,2), (3,3), (1,2,3), (2,2,2), (2,3,5) one has C₄ = C₅ = W. Check W of dimension zero, two or three. A positive order-four witness uses only W and W^⊥. An order-six positive witness with D₆ in W is also valid since W is contained in U.
* In the remaining lists U has dimension three. First use any positive order-four witness with D₄ = 0 and D₈ perpendicular to U, or a positive order-six witness with D₆ in U. Both are independent of the refinements.
* For (1,3,4), C₂ = C₃ is a line in U. For (3,4,5) both spaces are zero. In each case a negative order-four witness needs only these spaces and U.
* For (2,2,4), C₂ = 0, C₃ = C₄ is a plane in U, and C₅ = C₆ = U. The checker takes all 183 planes in each remaining three-space and verifies a witness for every one, using the full flag when necessary.

Every exhibited vector belongs to N and has norm 4, 6 or 8. Since N is a sublattice of L, the choice of gluing to F cannot remove any of them.
