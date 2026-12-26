# Mixed characters of U₃(3) and U₃(3).2 in rank 84

Let L be a positive integral 3-modular lattice of rank 84 and minimum squared norm 16. Let G = U₃(3) and H = U₃(3).2. We refine the mixed-character screen, allowing any number of different rational constituents, including trivial summands. As in that screen, a row counts as mixed if it uses at least two distinct Galois orbits of complex characters. All actions here are faithful. Surviving rows are necessary conditions only.

| Check | G | H |
|---|---:|---:|
| Existing mixed screen, including the two characteristic-three factors | 118 | 3,190 |
| Projectivity at 7 | 54 | 769 |
| Order-eight gluing at 2 | 49 | 674 |
| Character of the 7-normalizer on the fixed space | 49 | 266 |
| Its involution on the discriminant group at 3 | 49 | 232 |

Among the 232 extension rows, 227 restrict to 37 distinct mixed rows for G. The other five restrict to six copies of the irreducible of degree 14, GAP row 6 of G. That isotypic base action lies outside the mixed screen for G.

The compression test removes one further character for each group.
The final lists retain 48 mixed base characters and 231 mixed extension
characters. [Additional exclusion](supplement/compression.md) · [Final candidates](final-candidates.json)

The lattice-level follow-up excludes 26 of the 48 mixed base characters.
The remaining 22 pass the stated tests. [Lattice proofs and verifiers](lattice-tests/README.md) · [Remaining base characters](lattice-tests/remaining.json)

## Reproduction

Use the prior mixed-screen directory containing screen.py and core-tables.log. Run the following from this directory, substituting the paths to those inputs.

    python3 verify_u3_mixed.py PATH_TO_MIXED_SCREEN
    python3 verify_u3_mixed.py PATH_TO_MIXED_SCREEN --regenerate gap --ct PATH_TO_INPUTS/ctchecks.json

The first command uses normalizer.log. The second repeats the finite group calculations in normalizer.g with GAP, CTblLib and PrimGrp. Both compare every retained ordinary character and possible 42-dimensional composition vector with candidates.json. Its components are pairs of one-based GAP row lists and their common multiplicity. The keys of fixed are zero-based class indices as in screen.py. The quotients are composition multiplicities in the mod-3 table order. The earlier export.g regenerates core-tables.log.

The required prior geometric inputs are the proofs two84.md, prime-orders84.md and the rank-12 identification in cyclic-blocks84.md. In particular L is even. Every row entering these checks has trace zero on elements of order seven. For a Sylow group P of order seven, F = L^P has rank 12 and its Gram matrix divided by seven gives a lattice K of determinant 3⁶. The lattice K has elementary discriminant at 3. Both K and √3 K* have minimum at least 4, since the corresponding unscaled fixed lattices have even norms divisible by seven and minimum at least 16. Thus K is Coxeter–Todd as in the cited rank-12 result.

## The permutation representation at seven

Write T for G or H and M for L over the 7-adic integers. As M is unimodular and its fixed part primitive, orthogonal projection onto that part maps M onto the dual of the fixed part. Because the fixed pairing is seven times a unimodular pairing, the group sum of P maps M onto its fixed part. Modulo seven this sum is (p−1)⁶ for a generator p and has rank 12. Thus p acts on M/7M by twelve Jordan blocks of length seven. Lifting cyclic generators and reducing the resulting basis modulo seven proves M is free over the 7-adic group ring of P.

Consequently M is projective over the 7-adic group ring of T. Indeed a lift through a surjection is possible first over P, then one averages its translates over T/P and divides by the unit [T:P]. This argument also applies to the sign twist for H.

Both groups act doubly transitively on 28 points. Their permutation characters are the sum of the trivial character and a degree-27 irreducible. For H this irreducible is row 13, since an outer involution has four fixed points. Twisting by the nontrivial linear character gives rows 2 and 14.

For clarity, suppose the trivial character occurs a times in M over the 7-adic field. Choose a basis of the invariant integral linear functionals. Their span is primitive in the dual module, so together they give a surjection onto the trivial module of rank a. Lift each through augmentation from the permutation module on 28 points using projectivity. The projections of the lifted maps onto the rational augmentation subspace must be linearly independent. Otherwise a primitive integral linear combination would take values in the line of constant functions and its augmentation would be divisible by 28, contrary to surjectivity. Hence the degree-27 constituent occurs at least a times.

For G the necessary inequality is m₁ ≤ m₁₀. For H the two inequalities are m₁ ≤ m₁₃ and m₂ ≤ m₁₄, with mᵢ denoting multiplicity of GAP row i. In this screen, trace zero at seven then forces equality in each and removes the degree-six constituents.

## Order-eight gluing

Take an order-eight element x of G in class 8A and set t=x⁴. When the trace of t is −12, its fixed lattice has rank 36 and Gram matrix two times a unimodular matrix over ℤ₂, by two84.md. Write A and B for the positive and negative eigenspace intersections of t in L over the 2-adic integers. Projection identifies L₂/(A ⊥ B) with A*/A ≅ A/2A as a module for x, since L₂ is unimodular. The same module is isomorphic to B*/B.

On B the minimal polynomial of x is the eighth cyclotomic polynomial. Therefore B* is a torsion-free module of rank 12 over the discrete valuation ring ℤ₂[ζ₈], hence free. It follows that A/2A is generated by at most 12 elements over the group ring of x. Lifting these generators and applying Nakayama's lemma shows that the rational x-module of A has multiplicity at most 12 for each irreducible of the cyclic group of order four. In terms of traces τ on L, these multiplicities are

    a = (84 + τ(t) + 2τ(x²) + 4τ(x))/8,
    b = a − τ(x),
    c = (84 + τ(t) − 2τ(x²))/8.

The checker applies this bound to both G and restrictions from H. It uses only this one order-eight class and the stated trace case.

## Order-six actions on K

For H choose v of order six in the normalizer of P. The GAP checks give that v³ is an outer involution and v² is in class 3B, with centralizer of order 18 in H. Each of v, v², v³ acts nontrivially by conjugation on P. Thus all products of each such element with P are conjugate to it under P. Averaging over P shows that the trace triple on K agrees with the traces on L in the H classes 2B, 3B and 6B, respectively. The restriction to G uses just the middle entry. This calculation permits actions on K of order properly dividing six.

To certify the full automorphism group of K, normalizer.g checks that the supplied matrices preserve the Gram matrix and generate a group of order 78,382,080, by permutation action on 756 spanning vectors. Here is an independent upper bound. The discriminant space of K is of minus type over the field of three elements, from the opposite form to A₂⁶ in the rank-12 identification. Its orthogonal group has order

    2 · 3⁶ · (3³+1) · (3²−1) · (3⁴−1) = 26,127,360.

The kernel of the action on this space has order at most three. Indeed the vectors of norm 4/3 in K* occur in triples with sum zero in each represented class, as shown in cyclic-blocks84.md. Fix one such vector w. The GAP computation with all vectors scaled by three finds 80 vectors y in classes different from ±w whose inner product with w before scaling is 2/3. They span dimension 11. Within its triple such a y is unique, since a second one would force the third to have inner product −4/3 and hence equal −w. Thus a kernel element fixing w fixes the entire 11-space pointwise. A nonidentity such element would be a reflection. The primitive rank-one negative eigenspace would have determinant at most two away from three by involution averaging, and its counterpart in √3 K* has the complementary 3-exponent. One of these two rank-one lattices would have determinant at most two, contradicting minimum four. The kernel therefore acts freely on the three choices of w in its class, proving the bound.

The resulting GAP permutation group has 155 conjugacy classes. For every class represented by x with x⁶=1, we record the three traces of x³, x², x and the fixed dimension a of x³ on the radical of K/3K. There are 60 distinct quadruples. The radical identifies with 3K*/3K and has dimension six.

In L/3L the corresponding radical is 3L*/3L. Taking P-invariants is exact at three and identifies its P-fixed part with the radical for K, since division of the pairing by seven is by a unit. On a 42-dimensional radical candidate, the trace of v³ on this six-dimensional part is the full Brauer trace of v³ on that candidate. Indeed all v³p for p in P are conjugate involutions, and the averaging calculation holds for Brauer characters on the subgroup of order 14 by ordinary lifting in coprime characteristic. If that trace is b the required fixed dimension is (6+b)/2. Comparing with the recorded fourth entry enforces the last test.
