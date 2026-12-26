# Excluding the last SL₂(7) character

Together with [the central and local tests](cover.md), this excludes every
faithful SL₂(7) action, and hence every faithful action of either extension
by a group of order two. We use squared norms. As before the target is a
positive definite integral 3-modular lattice L of rank 84 and minimum 16.

## Splitting the rank-36 lattice

Let A be U with its pairing divided by two, U the positive lattice of
the central involution. Its determinant is 3¹⁸, its 3-discriminant is
elementary, and its minimum is at least 8. The same minimum bound holds
for √3 A*, by applying the same construction to √3 L*. Indeed the
eigenspaces split at odd primes and the projection of L to U at two is
U* = (1/2)U locally. The lattice A is even because a fixed-point-free
element of order seven leaves the norm modulo two invariant, and its
seven powers sum to zero as endomorphisms.

Write G = PSL₂(7) = GL₃(2) for the quotient acting on A. With a=2
the two rational orthogonal parts have characters 4χ₄ and 2(χ₂+χ₃)
in the numbering of the cover. Write Y and Z for their intersections
with A, of ranks 24 and 12. The first part is four copies of the
augmentation representation W on the seven nonzero vectors of 𝔽₂³.
The second consists of two copies of a conjugate pair of degree three.

At all odd primes these parts split integrally. Indeed their reductions
have disjoint composition factors. At three the three characters are
distinct simples. At seven χ₄ reduces to 1+5 and the other two to 3.
Away from the group order the central idempotents suffice. A nontrivial
gluing quotient of the projections would give a common simple factor.

At two the glue is elementary. Take C of order three and an involution t
inverting it. On each degree-three constituent the C-fixed line is
negative for t, and on W the C-fixed plane is positive. This follows by
averaging over C, since all elements of tC are involutions. Thus for
the Z-projection e and averaging idempotent f for C,

    2 e f = (1−t) f.

The images in A of the conjugate averaging operators span locally at two.
Indeed each simple factor of A/2A is one of the two three-dimensional
simples and has a nonzero C-fixed space. A nonzero quotient by the span
would therefore contradict exactness of taking C-invariants. Nakayama's
lemma gives the claim. Consequently 2eA lies in Z locally at two.
Unimodular gluing at two identifies the full elementary 2-discriminants
of Y and Z.

Write det Z = 2ˢ 3ᵛ. The rank-12 density bound 0.06280 in
lattice-certificates/proofs/fixed-spaces.md gives

    8¹² ≤ 4¹² (0.06280)² 2ˢ 3^min(v,12−v).

The two inequalities used here are those for Z and its scaled
3-partial dual, the corresponding part of √3 A*. Thus v=6 and s≥11.
Since the Gram form modulo two is alternating and the 2-discriminant
is elementary, s is even, hence 12. All pairings in Z are even.
Write Z=√2 K. The lattice K is even by the same order-seven argument.
It has determinant 3⁶, elementary 3-discriminant, and K and √3 K*
have minimum at least 4. Thus K is Coxeter–Todd, by the rank-12 theta
and identification arguments of lattice-certificates/proofs/seven-squared84.md
and cyclic-blocks84.md. In particular det Y=2¹² 3¹².

We need the module structure of the glue at two. It is isomorphic
to Z/2Z, a semisimple sum of two copies of each of the two distinct
three-dimensional simples. To see semisimplicity, extend scalars to
the integers of a splitting field at two. The two degree-three types
split integrally by their restrictions to the cyclic group of order
seven, whose two distinct orbits of three nontrivial characters are
disjoint. On each type a stable lattice in one copy has absolutely
irreducible reduction. The image of the group algebra therefore spans
the full matrix algebra after reduction, hence over the local integers
by Nakayama. Matrix units then split any stable lattice in a sum of
copies into copies of that lattice. This proves semisimplicity, which
descends to the binary field. Both binary simples are defined there,
as the natural GL₃(2) module and its dual.

## Classifying the augmentation part

Use W also for the standard root lattice A₆ on seven points, with
the dot product. Absolute irreducibility identifies the rational
form on the Y-space as this dot product times a positive rational
multiplicity pairing H in dimension four. Put

    C₀ = { c : (e₁−e₂) ⊗ c ∈ Y }.

The same lattice works with any pair of distinct points by double
transitivity. Thus Y contains W ⊗ C₀. Pair two roots of inner
product one to see that H is integral on C₀. Its minimum is at
least four. We now describe all possible enlargements of W ⊗ C₀
inside Y locally.

At primes other than two and seven, W has absolutely irreducible
reduction and no enlargement is possible. Indeed a first layer
annihilated by the prime would contain a full copy of the reduction
tensored with one nonzero multiplicity vector. This contradicts the
definition of C₀. Here and below that definition commutes with
localization since it is an intersection with a rational subspace.

At seven W modulo seven has a unique simple submodule, the constant
line. The quotient is simple of dimension five. The extension does
not split, since a seven-cycle acts by one Jordan block of length six
on the augmentation space. The corresponding simple enlargement is
W*, with generator (e₁+⋯+e₆−6e₇)/7 modulo W. On W* the two factors
are reversed by duality.

At two the unique simple submodule of W modulo two is the
three-dimensional binary simplex code of the Fano plane. Its seven
nonzero words are complements of lines. Indeed a weight-two word
generates the full augmentation space. Two distinct weight-six words
sum to a weight-two word. A weight-four word outside the simplex code
is the complement of a basis of 𝔽₂³. Replacing one basis vector by its
sum with another produces a translate differing by a weight-two word.
This proves the assertion. The quotient is the other three-dimensional
simple by the dot product and total isotropy of the simplex code.
Let R be the Fano point-line incidence matrix, identifying lines and
points by the binary dot product, restricted to W. Then R²=2I and
RᵀR=2I in orthonormal coordinates. Modulo two its image on W is the
simplex code, since differences of line vectors generate that code.
The corresponding simple enlargement is W′=(1/2)RW. Its action is
the line action, interchanging the two simple types through the duality
automorphism of GL₃(2).

At either exceptional prime p, the first layer of Y modulo W ⊗ C₀
lies in (W/pW) ⊗ (C₀/pC₀). Its image there is precisely the simple
submodule of W/pW tensored with a subspace Dₚ of C₀/pC₀. Here is a
justification of the assertion that only the simple submodule occurs.
If the image projects nontrivially to the simple head copies, choose
a simple submodule of that projection with multiplicity direction d.
Lift it and factor out the intersection with the socle copies,
which have some multiplicity space D. If d is outside D, a functional
vanishing on D but not on d would split W/pW, impossible. If d is in D,
the remaining lift to the other socle directions is zero because the
two simple types are inequivalent. The whole copy in direction d is
then present, contrary to the definition of C₀.

Choose a local multiplicity basis adapted to Dₚ. Adjoining this first
layer replaces W by W* at seven or W′ at two in exactly those basis
directions. There is no further enlargement. A new simple submodule
would have to lie in the socles of the unchanged or of the changed
summands, as their types differ. In the first case it was already in
the first layer. In the second it adjoins (1/p)W in a multiplicity
direction, again impossible by the definition of C₀. This uses the
fact that ((1/p)W) modulo the enlarged summand is exactly its next
simple layer, evident from the reversed factors.

At two the radical of Y/2Y is the 12-dimensional semisimple module
identified above. The socle, the sum of the simple submodules, also
has dimension 12 by the description of the four summands. Hence they
coincide. Each simple type occurs twice, forcing dim D₂=2. At seven
write b=dim D₇. Comparing determinants gives

    12 = 6 v₂(det H) − 12,
    0  = 4 + 6 v₇(det H) − 2b,
    12 = 6 v₃(det H).

Indeed the starting determinant is 7⁴(det H)⁶, and the enlargement
indices are 2⁶ and 7ᵇ. Thus b=2 and det H=2⁴ 3².

In fact all entries of H are even. For two unchanged summands, their
pairing on W is an H-entry times the dot product, so the whole socle
could not be radical if that entry were odd. For an unchanged and a
changed summand integrality requires the entry even since R has
nonzero reduction on W and W is unimodular at two. For two changed
summands use the factor 1/2 in the dot product on W′. Hence H=2C₁
with C₁ integral of determinant 9 and minimum at least two, with
elementary 3-discriminant by the tensor description at three.
The root-basis argument in the earlier mixed8/mixed8.md shows this
lattice is A₂ ⊥ A₂. Indeed the resulting root lattice has rank four
and determinant nine.

The nonzero vectors of D₂ cannot have representatives of C₁-norm
two. Otherwise a shortest vector in W′ (of squared length one) tensored with
this representative would have norm four in Y. Such a tensor belongs
globally to Y, since its only denominator is two. Every nonzero class
in A₂ modulo two has a root representative. Thus D₂ is a graph between
the two A₂ factors. Their automorphisms induce all of GL₂(2), so take
the diagonal graph. At seven D₇ is a totally isotropic plane for C₁
modulo seven by integrality of the W* generators. These give just
16 possibilities, which can include duplicates. No choice is omitted.

## Checking the gluing

Use coordinates eᵢ−e₇ for W. The checker forms Y from W ⊗ C₀ and the
two layers just described, with the displayed diagonal graph at two
and each plane at seven in reduced column echelon form. Ten of the
sixteen contain vectors of norm six. For the others, let G be an
integral Gram matrix of Y and M a binary basis of its kernel modulo two.
For a binary column c, the corresponding class in the 2-discriminant
is represented by Mc/2. The discriminant bilinear pairing, multiplied
by two, has binary matrix MᵀGM/2.

The 2-discriminant of Z identifies with K/2K and has binary pairing
the Gram matrix of K modulo two. Its 378 classes represented by
norm-four vectors of K have norm-two representatives in Z*.
For Y the checker obtains classes represented by norm-four vectors in
the 2-partial dual before rescaling. It uses a basis U₀ for the inverse
image of the radical of G modulo two and the form U₀ᵀ G U₀/2.
A vector of norm eight there gives a representative of norm four
after dividing the original coordinates by two.

Every gluing is an equivariant binary isometry of the two discriminant
spaces. It suffices to test equivariance under the subgroup of order
21 acting by multiplication by a generator of 𝔽₈* and by Frobenius.
On K one can fix the image s of the first generator as in
lattice-certificates/inputs/seven84codes.json. All elements of order
seven are conjugate by the argument and check in seven-squared84.md.
For completeness the checker enumerates every possible image t of the
second generator by taking the images of two norm-four vectors whose
s-orbits span. Their images determine the map via ts=s²t. The Gram
identities and integrality are tested exactly. Of 84 intertwiners, 21
satisfy t³=1.

For each remaining Y and each t the checker solves the two binary
intertwining equations. The space has dimension eight. Of its 256
elements, 36 are invertible, and six per t preserve the binary pairing.
For every one of the resulting 126 maps per Y, at least 126 of the
norm-four classes from Y map to norm-two classes from Z. Each such
pair lifts to a vector of norm six in A. This contradicts minimum
eight, completing the exclusion.

Run the check with the earlier lattice-certificates directory as the
argument. It needs Python, NumPy and cypari2 with assertions enabled.

    python3 -B final_case.py /workspace/lattice-certificates
