# Two extremal lattice targets

The convention is squared length. All lattices here are even, integral and positive definite. The experiments are samples. Different parameter choices may produce isometric lattices. No case in this report has a certified extremal minimum.

## Exact restrictions at rank 84

An even 3-modular lattice of rank 84 and minimum 16 would have 119,421,161,244 minimal vectors. The order of any group acting freely on those vectors must divide this number. The shell size follows from the extremal theta series.

**A determinant obstruction to the proposed rank-42 tensor factor.** Suppose a rank-42 3-modular lattice B has a compatible action of an imaginary quadratic field K of discriminant −d, with complex conjugation acting as the adjoint. Over the rationals this is the trace form of a Hermitian space of dimension 21. Diagonalize over K. Each diagonal coefficient is rational and contributes d times a rational square to the trace determinant. A rational change of basis only multiplies the determinant by a square. Therefore

    3^21 = det(B) ∈ d^21 · (Q×)^2.

This forces K = Q(√−3), ruling out both d = 8 and d = 11 in PLAN.md §5, Step 3. In the remaining field the Hermitian rank-2 unimodular factor A has an even trace lattice of determinant 9. The rank-4 Hermite bound gives trace minimum at most √2 · 9^(1/4) = √6, hence 2. Its Hermitian minimum is 1. A split tensor has squared length at most 8 by the extremal bound on B. This construction cannot reach 16.

The same determinant argument applies to any even 3-modular factor of rank 2r with odd r. It rules out two more tensor formats for reaching 16. The complementary Hermitian unimodular factor over the Eisenstein integers has even 3-modular trace form, since its trace dual is the lattice scaled by 1/√−3. For rank 14 times Hermitian rank 6 the split bound is 4 · 4 / 2 = 8. For rank 6 times Hermitian rank 14 it is 2 · 6 / 2 = 6. This argument leaves the rank 12 times Hermitian rank 7 case open.

**Four full ideal-lattice families.** For m = 43 or 49 and d = 8 or 11 consider the compositum of Q(ζ_m) and Q(√−d). The order of 3 modulo m is 42 in both cases, so 3 is inert in the cyclotomic field and splits in the quadratic field. In the compositum the two primes above 3 are exchanged by conjugation and both have residue degree 42. For the trace form Tr(α x conjugate(y)) on a fractional ideal I with α totally positive in the real subfield, the determinant is the absolute norm of α I conjugate(I) times the different, with all factors inside the norm. That ideal is invariant under conjugation. Its exponents at the two primes above 3 are equal, so the determinant has 3-adic valuation divisible by 84. The required valuation is 42. This excludes these four families, leaving other fields and other types of construction open.

## Rank 96 from gluing extremal 48-dimensional lattices

An even unimodular rank-96 lattice of minimum 10 would have 565,866,362,880 minimal vectors.

Let P and Q be extremal even unimodular rank-48 lattices of minimum 6. Choose an isometry f between their spaces modulo 2 with quadratic forms x²/2 mod 2. Form

    L = { (x,y)/√2  |  x ∈ P, y ∈ Q, [y] = f([x]) }.

The index before scaling is 2^48, so the determinant after scaling is one. Matching quadratic forms gives evenness and hence integrality. A nonzero vector from the zero coset has squared norm at least 12. Otherwise both coordinates have squared norms at least 6 and agree modulo 4. The only pairs yielding squared norm below 10 are

    (6,6), (6,10), (10,6), (8,8).

Thus avoiding all four pairs is necessary and sufficient by the extremal bound. This is an exact test for this family. No such f was established here.

**Consequence for a free Hermitian rank-2 factor.** Suppose P carries an action by the maximal order of an imaginary quadratic field, with conjugation as adjoint. For the free Hermitian brick with diagonal entries 2 and (1 + N(a))/2 and off-diagonal entries a and conjugate(a), completion of the square realizes the tensor form on P × P as

    ( ||2x + a y||² + ||y||² ) / 2

up to replacing a by its conjugate. When 2 splits, the order modulo 2 is F₂ × F₂. The norm N(a) is odd, so a reduces to the only unit, namely 1. For any y of norm 6 take x = (1−a)y/2 in P. This gives a vector of norm 6. Thus every such free brick fails over a field in which 2 splits. The statement does not assume a general projective module has this basis.

There is a sharper consistency check. By the spherical 11-design theorem for the minimal shell of an extremal even unimodular lattice in dimension divisible by 24, the first five moments of t = x² − 10 on the minimal shell agree with the sphere. For a uniform sphere point, x²/20 has the Beta(24,24) distribution. The odd moments vanish, E[t²] = 100/49 and E[t⁴] = 30000/(49·51). The five possible values of t and the moments of orders 0 through 4 determine the following distribution.

| x² | y² | Required number of ordered vectors |
|---:|---:|---:|
| 6 | 14 | 5,660,928,000 |
| 8 | 12 | 121,709,952,000 |
| 10 | 10 | 311,124,602,880 |
| 12 | 8 | 121,709,952,000 |
| 14 | 6 | 5,660,928,000 |

In particular the average number of norm-14 partners per norm-6 vector of P must be 108, since P has 52,416,000 minimal vectors.

## How the samples were built

For conductor m let z be a primitive m-th root of unity and K = Q(z). The Gram form is Tr(x conjugate(y))/s on an ideal, with s = m/3 for rank 84 and s = m for rank 96. For each odd prime power q^e exactly dividing s, the exponents at conjugate primes over q sum to q^(e−1). At 2 for even m the ideal has the factor (1+i). This prescription follows from the cyclotomic different. The twisted samples multiply the ideal by Q/conjugate(Q), using PARI's first prime above the smallest prime congruent to 1 modulo m.

For rank 84, m = 129 or 147 and q = 43 or 7 respectively. Write P and P' for the two primes above q. For the untwisted family the ideal is P^a (P')^(k−a), k = 1 or 7 respectively. Because q splits in the Eisenstein integers, take a generator π of the prime below P of norm q. Then (π) = P^42, and (√−q) = (PP')^21. Thus (P/P')^21 is generated by π/√−q, an element of absolute value 1 at every embedding. This gives period 21 up to isometry. Conjugation sends a to k−a. The 11 representatives per conductor cover this untwisted family. Conjugation may change a twist, so the same representatives give only a sample for twisted cases.

For rank 96 the exponents at odd primes are chosen nonnegative and grouped by Galois action before twisting. The conductors are listed in the run instructions. The sample does not exhaust ideal classes or possible positive trace multipliers.

Each JSON entry stores the Gram matrix G, a vector x in that basis, its squared norm and the parameter tuple. At rank 84 it also stores an integral unimodular matrix U with Uᵀ G U = 3 G⁻¹. This explicitly proves 3-modularity. The integer equality xᵀ G x = norm proves an upper bound. A value below the target rules out that case. A value equal to the target leaves the case undecided.
