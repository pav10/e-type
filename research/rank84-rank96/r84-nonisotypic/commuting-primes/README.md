# Commuting prime-order symmetries

Let L be a positive definite integral 3-modular lattice of rank 84 and
minimum squared length 16. For an order-eleven element x, the fixed
lattice has rank four, determinant 11⁴3², and all pairings divisible
by 11. The divided form is even of determinant 9 with elementary
3-discriminant and minimum at least 2. The rank-four root-basis argument
identifies it as A₂ ⊥ A₂. [Earlier fixed-space proofs](https://github.com/pav10/e-type/tree/ab5833fa7e781c224b31e4af79f894036843729c/research/rank84-rank96/lattice-certificates/proofs) · [Rank-four root-basis argument](https://github.com/pav10/e-type/blob/ab5833fa7e781c224b31e4af79f894036843729c/research/rank84-rank96/r84-psl8/mixed8.md)

## Elementary abelian groups of order a power of three

Let E = C₃ʳ centralize x. The nontrivial rational irreducibles of E
are each of dimension two, labeled by the projective points of its
dual over the field of three elements. The x-moving space has dimension
eight over Q(ζ₁₁), which is disjoint from Q(ζ₃). Write a₀ and aᵢ for
its multiplicities of the trivial and nontrivial E constituents.
On the x-fixed space let the corresponding multiplicities be f₀ and bᵢ.
Thus a₀ + 2∑aᵢ = 8 and f₀ + 2∑bᵢ = 4.

The rational E projectors are integral at eleven, so each component
is unimodular there. If its x-fixed dimension is f and its x-moving
cyclotomic multiplicity is m, the 11-discriminant of the fixed part has
order 11ᶠ. It embeds in the kernel of x−1 on the moving rational space
modulo its lattice, of order 11ᵐ. In particular f₀ ≤ a₀ and bᵢ ≤ aᵢ.
The occupied labels on the moving part must span the dual. An element
g of E of order three has fixed rank

    10 a₀ + f₀ + ∑_{i(g)=0} (20 aᵢ + 2 bᵢ).

It must be zero or between 22 and 48, inclusive.

When r=3 at least three labels have aᵢ>0. If a₀=2, a nonzero g
annihilating two such labels would have fixed rank at least 60.
Larger a₀ cannot supply three labels. For a₀=0, the same contradiction
holds if aᵢ≥2 for one label. There must be four distinct labels of weight
one, with every three independent. Inside the kernel of any given label
there are four projective points. The other three kernels meet it in
three distinct points. The fourth gives fixed rank 20+2bᵢ. Thus bᵢ≥1
at each of the four labels, contradicting ∑bᵢ=2. This rules out
C₁₁ × C₃³. [Character enumeration](eleven_three.py)

When r=2 the linear action on the four labels induces the full symmetric
group. The enumeration leaves 42 labeled characters in four patterns.
Fixed pairs record the rank of an order-three fixed lattice and the
dimension of its x-fixed part.

| a₀, f₀ | Nonzero pairs (aᵢ,bᵢ) | Fixed pairs | Outcome |
|---|---|---|---|
| 0, 0 | (2,0), (1,1), (1,1) | (40,0), (22,2), (22,2), (0,0) | Excluded |
| 0, 0 | (2,1), (2,1) | (42,2), (42,2), (0,0), (0,0) | Excluded |
| 0, 0 | (2,2), (2,0) | (44,4), (40,0), (0,0), (0,0) | [Excluded by the cusp test](c11-c3-square/c11e2.md) |
| 2, 2 | (1,1), (1,0), (1,0) | (44,4), (42,2), (42,2), (22,2) | Excluded |

For the theta test let F be the order-three fixed lattice of rank r′
and determinant 3ᵗ, and put h=dim Fˣ. Elements of order three preserve
the two A₂ factors of Lˣ. The x-fixed part of F has the form 11 times
that of A₂^(h/2). The 3-exponent of the x-moving part is a multiple of
five by the residue degree of 3 modulo 11, and it is even by the
cyclotomic determinant square class. Hence t ≡ h/2 modulo 10.
The x-fixed part of 3F* has form 33 times that of A₂^(h/2).
Indeed F is unimodular at eleven by the order-three averaging, so
at eleven (F*)ˣ equals Fˣ. At the other primes ordinary duality of
Fˣ applies. The vector scaling by three and A₂ duality give the stated form.

Use the weight-r′/2 eta basis and inversion from the earlier order-three
proof. Its initial coefficients give a unit lower triangular system,
so the coefficients in the basis are integers. Input counts are
nonnegative even integers at every positive index. Modulo 11 they
equal the counts of the corresponding x-fixed space. The verifier
uses these constraints through index 55, with the stated minimum gaps
and the Blichfeldt bound. For rank 22 the affine integer solution has
at most one free parameter, and all the checked coefficients must
be nonnegative. The pairs (22,2) and (42,2) fail these tests.
[Theta verification](eleven-three-theta.log)

In the pattern that passes the initial theta tests the rank-40 and rank-44 spaces are each fixed
by one subgroup of E and moving for another. The bound min(3F*)≥16
therefore applies to both. The allowed determinant exponents at three
are respectively 40 and either 42 or 52. The shared index is at most
3²⁰ since the rank-40 space is the moving space for an order-three
operator. Its square is 3 to the power 40+t₄₄−42, so t₄₄=42. This
pattern accounts for 12 labeled characters. The denominator-three cusp
excludes all of them. [Final exclusion](c11-c3-square/c11e2.md)

## Commuting involutions

For a commuting involution y with both signs present, suppose
rank L^(y=±1) = 10m₊,₋ + f₊,₋. The involution rank restrictions give
m₊=m₋=4. The 11-exponents of the x-moving lattices equal f₊ and f₋
by unimodular gluing at eleven. They are even by the cyclotomic
determinant square class. Thus the three labeled characters of
C₁₁ × C₂ have f₊=0, 2 or 4.

The level-12 tests apply the six-cusp involution formulas and impose
cyclic orbit congruences on the four ordinary theta expansions.
At 2 and at 3, the x-moving exponents for each eigenspace are multiples
of ten from the residue degrees and parity. In norms 16 through 20
there are no x-fixed vectors. The resulting rank-40 case has exponents
(s,t)=(40,20) at 2 and 3, so the rank-44 complement has (40,22).
At rank 42 the congruences first leave s=32 and smaller t=20 or 21.
The x-fixed rank-two sublattice divided by 11 thus has 2-exponent two.
It comes either from interchanging the A₂ factors, giving Gram form
2A₂, or reflecting in both, giving a diagonal form with entries 2 or 6.
Comparing the full fixed counts in the four partial duals leaves the
diagonal form (2,6) and t=21. These results retain two character
patterns up to exchanging signs.

The same check excludes an order-eleven element commuting with an
involution that has a 36-dimensional eigenspace. All four theta
series fail the orbit congruences at squared length 16 or 18. If a
fixed-point-free order-seven element commutes with such an involution,
the congruences leave one theta series, with 646,380 vectors at
squared length 16. [Involution verification](commuting-verification.log)
