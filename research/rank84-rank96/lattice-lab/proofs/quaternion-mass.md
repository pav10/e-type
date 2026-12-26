# The Hermitian mass used here

Let F be a totally real field of degree d, and D a quaternion algebra over F ramified at every real place and at a set R of finite places of odd characteristic. Write O for a maximal order. On right Dⁿ take the usual positive Hermitian form with canonical conjugation. The mass of the integral unimodular genus, with **full O-linear isometry groups**, is

    ∑_[M] 1/|Aut(M)| =
      2^(−nd) ∏_{j=1}^n |ζ_F(1−2j)| ∏_{v∈R} ∏_{j=1}^n (q_v^j + (−1)^j).

This is the principal quaternionic Hermitian mass formula. Here is a derivation to specify the local factors and normalization. The global input is the Tamagawa number theorem for simply connected semisimple groups. We also use the Hasse–Schilling–Maass norm theorem. By diagonalization and the latter theorem, every positive definite space is rationally equivalent to this one. There is a single unimodular local type. At split places Morita equivalence gives the unique perfect alternating form over the local integers. At ramified places reduction modulo the division uniformizer gives a nonsingular Hermitian form over the quadratic residue field. Split off a vector of unit norm and proceed inductively, using surjectivity of the reduced norm on units.

## Volumes

Write G for the isometry group, an inner form of Sp(2n) of dimension m = n(2n+1). Thus G is simply connected and semisimple, compact at infinity. On its skew-Hermitian Lie algebra use the volume density from the bilinear form

    (X,Y) ↦ −Trd(XY).

Here Trd on the matrix algebra includes the sum on the diagonal. At finite places give the integers additive volume one and include the square root of the absolute Gram determinant of this form. At real places use the Riemannian volume. Relative to a rational invariant form these factors multiply to one by the product formula. In this normalization the adelic quotient has volume |disc F|^(m/2), since the Tamagawa measure has the additional factor |disc F|^(−m/2). Decomposing into the double cosets with right subgroup G(F_∞) times the compact lattice stabilizers gives the mass times the product of the local volumes. The stabilizer of a coset in G(F) is exactly the finite group of O-linear lattice isometries.

At a split finite place the integral Lie algebra in symplectic coordinates has blocks A, B, C, −Aᵀ with B and C symmetric. In the trace form the A-block contributes a determinant factor 2^(n²) and the two off-diagonal symmetric blocks contribute 2^(n(n−1)), up to sign. The group scheme is smooth, and the number of points in the residue field divided by q^m gives the usual symplectic group factor. The local volume is therefore

    |2|_v^(n(2n−1)/2) ∏_{j=1}^n (1−q^(−2j)).

At an odd ramified place each of the n trace-zero diagonal blocks and n(n−1)/2 quaternionic off-diagonal blocks contributes valuation two to the determinant. This follows from the maximal-order trace discriminant, removing a unit scalar direction for a diagonal block. Over the residue field the order is the quadratic field with a square-zero generator Π satisfying Πa = āΠ. Conjugation sends Π to −Π. The unitary reduction has quotient U_n(q) and kernel of size q^(n(n+1)), since the coefficient of Π in the kernel is a symmetric matrix over the quadratic field. The equations are smooth by the derivative X ↦ X+X* at odd residue characteristic. Thus the volume is

    q^(−n(n+1)/2) ∏_{j=1}^n (1−(−1)^j q^(−j)).

The ratio of the split volume to this one is exactly ∏(q^j+(−1)^j).

For a real place use the fibration Sp(j) → S^(4j−1) given by the first column of a compact quaternionic unitary matrix. The fiber is Sp(j−1). In the horizontal tangent space the three pure imaginary coordinates have squared scale 2 and the 4(j−1) off-diagonal coordinates have squared scale 4 relative to the unit sphere. Hence each step multiplies volume by

    2^(3/2 + 4(j−1)) · 2π^(2j)/(2j−1)!.

Combining this with the factors above 2, the expression for the mass before the correction at R is

    |disc F|^(m/2) ∏_{j=1}^n ζ_F(2j) ((2j−1)!/(2π)^(2j))^d.

The functional equation of the Dedekind zeta function gives the stated formula.

## Values used in the computations

For F = ℚ, R = {3} the masses for n=2 and n=3 are 1/288 and 13/72576. For R = {17} the rank-three mass is 8903/1134. For F = ℚ(√17), R empty, the zeta values at −1, −3, −5 are respectively 1/3, 41/30, 5791/63. They follow from

    ζ_F(1−k) = (B_k / k²) 17^(k−1) ∑_{a=1}^{16} (a/17) B_k(a/17)

for even k, using Legendre symbols and Bernoulli polynomials. The rank-one and rank-three masses are 1/12 and 237431/362880.
