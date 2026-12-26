# Two further central covers at rank 84

Consider an integral positive definite 3-modular lattice L of rank 84
and minimum squared length 16. For a faithful action of SL₂(7), the
table 2.L3(2), the following tests leave just the character

    2(χ₂+χ₃) + 4χ₄ + 4(χ₉+χ₁₀).

For the GAP table Isoclinic(2.L3(2).2) only one extension passes,

    2χ₃ + 2(χ₄+χ₅) + 2(χ₁₁+χ₁₂+χ₁₃+χ₁₄).

Indices are row numbers in the indicated tables. These are necessary
conditions. [The final case](positive.md) rules out the remaining base
character, and hence its extension. The other double cover 2.L3(2).2
was already excluded.

## Central involution and order seven

Let z be the central involution of SL₂(7), and write U,B for the
positive and negative eigenspace intersections in L. The three possible
negative Galois orbit sums, with the required doubling for alternating
complex representations, have dimensions 8,24,16. Faithfulness and
the involution restrictions in lattice-certificates/proofs/two84.md
therefore give rank B equal to 40 or 48. In particular z cannot be −I.

Take P of order seven. Its fixed rank is 0 or 12. In the latter case
all pairings in the fixed lattice are divisible by seven, by
lattice-certificates/proofs/prime-orders84.md. At seven the two
eigenspaces of z split integrally and are unimodular. If one has
dimension n and P-fixed rank r, then r ≤ (n−r)/6. Indeed the local
fixed lattice has discriminant at least 7^r. Its discriminant group
is equivariantly isomorphic to that of the moving part by unimodular
gluing. This latter group is fixed by P, so embeds in the kernel
of p−1 on the rational moving space modulo its lattice for a generator p.
The kernel has order 7^((n−r)/6) by the cyclotomic determinant.
Summing the inequalities forces equality in both, and thus both n
are multiples of seven. Neither possible rank of B permits this.

With P acting without fixed vectors the only available orbit sums
are the positive χ₂+χ₃ and χ₄, and the negative 2(χ₉+χ₁₀).
Thus B has dimension 48 and character 4(χ₉+χ₁₀), while U has dimension
36 and character a(χ₂+χ₃)+(6−a)χ₄ with 0 ≤ a ≤ 6.

## The glue at two

Work locally at two. The cited involution theorem gives determinant
valuation 36 for U and all its pairings even. Its discriminant group
is U/2U by division by two. Unimodularity of L identifies this group
equivariantly with B*/B. The latter is identified by multiplication
by two with the radical D of the form on V=B/2B. In particular
D ≅ U/2U has dimension 36 and Q=V/D has dimension 12.

Choose s of order eight and u=s² of order four, so u²=z.
On B we have s⁴=−I, hence (s−1)⁴ is twice an invertible integral
operator at two. In fact its half is −2s³+3s²−2s, invertible modulo two.
Consequently the image of s−1 on B has index 2¹² and contains 2B.
On V, s therefore has twelve Jordan blocks, all of length four.

The mod-two reductions of both χ₉ and χ₁₀ consist of the two degree-three
simple characters of PSL₂(7). Over the algebraic closure Q thus has
four degree-three composition factors. The nonidentity involution
induced by u in the simple group PSL₂(7) acts nontrivially on each.
On a three-space in characteristic two its difference from identity
has rank one. Rank is at least the sum of the ranks on successive
subquotients. Thus u−1 has rank at least four on Q.

On V the kernel of u−1 equals its image and has dimension 24.
Its intersection with D has dimension at most 20 by the rank on Q.
Consequently r = rank(u−1 on D) is at least 16. On U, u has
positive and negative ranks 24−2a and 12+2a. Reduction modulo two
shows r ≤ min(24−2a,12+2a), since u−1 and u+1 coincide there.

On U, s has fixed rank 12 and negative rank 12−2a from the ordinary
characters. Thus s on D has at least 12 Jordan blocks by primitive
reduction of the fixed lattice, and at most 12 since D lies in V.
Write nᵢ for its block counts by length i. Then

    ∑ nᵢ = 12,    ∑ i nᵢ = 36,    n₃ + 2n₄ = r ≥ 16.

These imply n₁ = r−12 ≥ 4, then n₄ ≥ 8 and necessarily
(n₁,n₂,n₃,n₄) = (4,0,0,8). The operator (1−s)(1+s²) on U has
rational image in the negative s-eigenspace, since s⁴=I there.
Modulo two its rank is n₄. We obtain 8 ≤ 12−2a. Together with
16 ≤ 12+2a this leaves only a=2.

For the isoclinic extension, restriction to the index-two SL₂(7)
subgroup leaves only the character stated at the beginning. Both
possible class fusions give the same conclusion.

## Verification

Run the Python checker with the directory of the earlier mixed-character
results, containing core-tables.log and results.json. It revisits the
362 base and 2,790 extension rows passing that screen. There are no
additional isotypic actions, since none of the negative orbit dimensions
can divide 84.

    python3 -B verify_cover.py /workspace/rank84-mixed-results
    gap -A -q -r -T -x 4096 check.g

The GAP check uses CTblLib. It verifies the two class fusions, power
maps and mod-two composition factors. The Python check uses the
character data exported previously by export.g.
