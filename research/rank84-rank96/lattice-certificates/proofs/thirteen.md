# Rank 96 and a free order-13 element normalized by C₁₂

Suppose an even unimodular lattice in dimension 96 admits the split Frobenius group C₁₃:C₁₂ with faithful action, and the order-13 element has no nonzero fixed vectors. Then the lattice has minimum at most eight. This case is distinct from an order-13 element with fixed space of dimension 12.

## The flag

The same descent as for C₁₇:C₁₆ in frobenius-groups.md applies with p = 13 and h = 12. The rank over the cyclotomic field is eight. The invariant form is Tr(x* G y), where G is the Gram matrix of an integral positive definite unimodular lattice in dimension eight. By the classical low-dimensional classification of integral unimodular lattices it is either I₈ or E₈. For E₈ use the columns consisting of half the all-ones vector, the six differences eᵢ−eᵢ₊₁ for 2 ≤ i ≤ 7 and e₇+e₈. This gives an even integral Gram matrix of determinant one.

In the adapted local basis the nonnegative exponents vᵢ below 12 have multiplicities symmetric under v ↦ 11−v. Write C_t for the span modulo 13 of the basis elements with 12−vᵢ ≤ t. These form an increasing flag in the eight-dimensional space over 𝔽₁₃. They satisfy

    C_t^⊥ = C_{12−t},             U = C₆ = C₆^⊥.

Every centered array a(0),…,a(12) of integral eight-component columns yields a lattice vector ∑ⱼ ζ₁₃ʲ a(j)/13 exactly when

    D_t = ∑ⱼ j^t a(j) mod 13 lies in C_t       for 1 ≤ t ≤ 11.

Its norm is ∑ⱼ a(j)ᵀ G a(j)/13. This is the same Taylor expansion and trace calculation as for 17. We need only the even-indexed spaces. Put B = C₂ and V = C₄, so that B ⊂ V ⊂ U, allowing equality.

## Orbit calculation for U

The split eight-dimensional orthogonal space has

    2(13+1)(13²+1)(13³+1) = 10,462,480

maximal totally singular four-spaces. This follows by counting incidences with singular lines and passing to the split orthogonal quotient of dimension two less, beginning with two singular lines in a split plane. In the presence of the orthonormal coordinate model for E₈ we always use its orthonormal coordinates when applying reflections. The isometries used for I₈ are adjacent transpositions and a first-coordinate sign change. For E₈ they are adjacent transpositions and the reflections in e₁+e₂ and half the all-ones vector.

Here is a description of the encoding in polar13.cpp. It also permits verification by counting the image, without requiring a transitivity or classification assertion for a spin group. Use the exterior algebra of a four-space, with monomials indexed by subsets in increasing binary-mask order. For wedge and contraction operators wᵢ and cᵢ put

    D(x) = ∑ᵢ (xᵢ + 5xᵢ₊₄) wᵢ + (xᵢ − 5xᵢ₊₄) cᵢ .

Since 5² = −1 modulo 13, D(x)² is the squared norm of x. Multiplication by D(v) for a nonsingular v exchanges the two parities and takes a spinor annihilated by x to one annihilated by the reflection of x in v. This follows at once from the Clifford relation D(x)D(v)+D(v)D(x) = 2(x·v)I.

The program traverses projective eight-component spinors on both parities using reflections, starting at lines on the even side with

    s₀s₇ − s₁s₆ + s₂s₅ − s₃s₄ = 0.

For every starting line verify13.py checks a full four-space U in its annihilator. The annihilator is totally singular, so has dimension exactly four. Moreover a totally singular four-space annihilates at most one spinor line in the whole exterior algebra. For a proof, extend a basis of that space to hyperbolic pairs with D-operators aᵢ,bᵢ normalized to aᵢbᵢ+bᵢaᵢ = 1. Starting from a nonzero vector killed by all aᵢ, apply each subset of the bᵢ in order. The 16 results are independent by successively applying the corresponding aᵢ to any dependence starting with a term of largest degree. They exhaust the exterior algebra, and only the original line is in the common kernel. Thus the visited spinor lines give distinct four-spaces. The count checks coverage. The I₈ case has 21 orbits and E₈ has nine.

## Refinement and witnesses

The search uses coefficient arrays determined by a shorter array y. For b dividing 12 and s equal to 1 or −1 use

    a(2^(i+j·12/b) mod 13) = sʲ yᵢ       for 0 ≤ i < 12/b,   0 ≤ j < b,

then set a(0) by centering. The only possibly nonzero moments have indices divisible by b for positive sign, or congruent to b/2 modulo b for negative sign. The verifier expands each witness and checks the actual moments and the norm.

* Taking b = 6 with positive sign uses only U. This eliminates 11 of the 30 orbits by vectors of norm 6.
* For the other 19 orbits, stabilizer elements on U are verified by lifting words in the specified integral reflections. A subgroup of the stabilizer suffices. For each dimension the script enumerates all column echelon forms for subspaces of U. The counts by dimension are 1, 2,380, 31,110, 2,380 and 1. It computes the orbits using exterior coordinates. This gives 51,531 subspace representatives across the 19 cases.
* For each representative test b = 4 with positive sign treating it as V, and separately negative sign treating it as B. Each of these two tests yields 50,153 witnesses, of which 4,046 have norm 4 and 46,107 have norm 8.
* For each V still possible, take every B inside V whose orbit survived. When V equals U one may use orbit representatives for B. The verifier reconstructs all 2,607 pairs this way. For each pair there is a positive-sign b = 2 witness. Of these, 344 have norm 6 and 2,263 have norm 8.

This covers all flags. The program verify13.py recompiles and runs the orbit calculation in a temporary directory and uses the stored witnesses in proofs/stab13. It needs a C++17 compiler, Python and NumPy.
