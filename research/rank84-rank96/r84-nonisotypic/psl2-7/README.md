# Mixed actions of PSL₂(7) and PGL₂(7) at rank 84

For an integral positive definite 3-modular lattice L of rank 84 and minimum squared norm 16, the tests below leave **92 mixed rational characters of PSL₂(7)** and **223 of PGL₂(7)**. These are necessary conditions. Existence of lattices and sufficiency of the tests remain open.

The counts include faithful characters with at least two different rational Galois orbits for the group in the named column. The 223 extension characters restrict to 36 different base characters. Five of them restrict to the isotypic base character 12χ₇. The other 218 lie over 35 of the 92 mixed base characters.

| Test through this stage | PSL₂(7) | PGL₂(7) |
|---|---:|---:|
| Previous prime and mod-three tests | 293 | 5,449 |
| Nonzero fixed rank at seven | 286 | 5,446 |
| Projectivity for PSL₂(7) at seven | 105 | 1,453 |
| Projectivity for the full group at seven | 105 | 655 |
| Order-three action on the fixed lattice | 92 | 573 |
| Order-six action on the fixed lattice | 92 | 223 |

[Candidate rows](candidates.json) record multiplicities of rational orbit sums. The labels are the first GAP row of each orbit. For the base group the order is (1,2,4,5,6) of degrees (1,6,6,7,8), with row 2 summed with row 3. For the extension it is (1,2,3,4,6,7,8,9) of degrees (1,1,6,12,7,7,8,8), with row 4 summed with row 5.

## Reproduction

Run from this directory using Python 3 with assertions enabled. The included screen.py is the earlier mixed-character screen. Its GAP exporter is restricted here to the two relevant tables and supplemented by decomposition matrices at seven and a Coxeter–Todd check.

```sh
python3 -B verify.py tables.log checked.json
cmp checked.json candidates.json
```

Regenerate the exact input with GAP 4.14 and CTblLib 1.3.9 if desired.

```sh
gap -A -T -q -r -x 4096 reproduce.g > checked.log
python3 -B verify.py checked.log checked.json
cmp checked.json candidates.json
```

The earlier rank-84 certificates used here are two84.md, three84.md, prime-orders84.md and the rank-12 identification in cyclic-blocks84.md. The earlier screen allowed all nonnegative sums of rational Galois orbits of degree 84 with at least two nonzero terms, checking faithfulness, prime-order fixed ranks and compatibility with the two orthogonal factors of dimension 42 at three. Here the only primes are 2, 3 and 7. Both involution eigenspaces have ranks in 36 through 48 excluding 37 and 47, since neither group has central involutions. At order three the rank is zero or even from 22 through 48. At order seven it is zero or twelve. For the mod-three test, Frobenius and duality preserve each factor’s simple multiplicities, alternating simples require even multiplicities, and the fixed ranks must split equally between factors at order seven and for involutions with eigenspace ranks 36 and 48. The earlier tests are rerun before the new ones.

## Fixed-point-free order seven is impossible

Write S = PSL₂(7) and P for an order-seven subgroup. The base multiplicities are (t,a,b,d,k) for the trivial character, χ₃ + χ̄₃, χ₆, χ₇, χ₈ respectively. The degree-six constituent χ₆ is irreducible. By the ordinary table the P-fixed rank is t+d+2k. If zero, a+b=14 and the other three multiplicities vanish.

Let C be the sum in the integral group ring of the 21 involutions of S. On χ₃ and its conjugate this acts by −7, and on χ₆ by +7, by the character values −1 and 2. Hence C/7 is an orthogonal sign operator, integral away from seven. At seven the reductions of the two rational parts have disjoint sets of simple constituents. Each degree-three character reduces to the same simple of degree three. The irreducible degree six reduces to composition factors of degrees one and five. These assertions use the first decomposition matrix in tables.log.

Thus the two rational parts split integrally at seven. Indeed the quotient of L over the 7-adics by the sum of the two primitive intersections identifies with a subquotient of each projected representation. A nonzero quotient would have a common simple factor in the reductions, by filtering the projected lattices by powers of seven and using independence of the semisimplification from the lattice. Consequently C/7 preserves L at every prime. Its product with any involution of S is an involution of trace 2a+2b=28. This would give fixed rank 56, impossible. This argument also covers the restriction of any extension character.

## Projectivity at seven

In the other case the earlier fixed-rank theorem gives F = Lᴾ of rank twelve with Gram form divisible by seven. Its seven-adic discriminant is elementary by averaging, so the twelve elementary divisors there are all seven. Over the 7-adics the orthogonal projection of L onto F is F* by primitivity and local unimodularity. The norm operator N = ∑_{p∈P} p therefore maps L onto F locally. As F is primitive, N has rank twelve modulo seven.

For a generator u of P, N=(u−1)⁶ modulo seven. Thus on L/7L there are twelve Jordan blocks of size seven, exhausting dimension 84. This is a free module over the group algebra of P. L itself is free over the 7-adic group ring of P by lifting generators and comparing ranks. It is projective over the 7-adic group ring of either acting group. Indeed induction of the restriction is projective and splits onto L since the subgroup index is prime to seven.

After extending scalars to a splitting modular system, Brauer reciprocity says the ordinary character of a projective lattice is a nonnegative integer combination of the columns of the decomposition matrix. In the row order of the GAP table, each of the base multiplicities a occurs twice. Solving for the column coefficients gives

    (t, a, b−t, d),    k=a+b−t.

In particular b≥t. The equality already follows from rank 84 and t+d+2k=12.

For the extension use (p,q,a,h,d₁,d₂,r,s) in the candidate order. Its restriction has (t,a,b,d,k)=(p+q,a,2h,d₁+d₂,r+s), directly by restricting the table to the inner classes. The extension column coefficients are uniquely

    (p, q, s−h+p, r−h+q, h−q, h−p, d₂, d₁).

The checker multiplies these vectors back by the two matrices from GAP and enforces nonnegativity.

## Normalizers of P

The lattice K obtained from F by dividing the pairing by seven is even, of determinant 3⁶ with elementary discriminant. This follows from the fixed-space certificate, or from the elementary splitting at three and the same order-seven determinant calculation for √3 L*. The minima of K and √3 K* are at least four. Indeed both arise by dividing the squared norms on the respective P-fixed lattices by seven, and the resulting lattices are even with minimum at least 16/7. To obtain the shell count used in cyclic-blocks84.md, apply its s=24 theta calculation to 2K, with the pairing multiplied by four. Its determinant is 2²⁴3⁶, the first two partial-dual minima are at least 16 and the other two are at least 8. The first two theta series have only even indices. This gives 756 vectors of norm four in each of K and √3 K*. The rank-12 identification there now gives Coxeter–Todd.

In the action on the projective line over the field with seven elements, take P to be translations. The normalizer quotient acts by square multipliers of order three for S, and by all multipliers of order six for PGL₂(7). Every affine map with given multiplier different from one is conjugate by translation to the multiplier itself. Thus on K the trace of each nonidentity multiplier equals its trace on L, by averaging over P.

For a generator y of the order-three subgroup this trace is t+d−k=12−3k. If k=1 its moving lattice M in K has rank two. The projection of K* is M*, and (1−y)M* lies in K* because the operator kills the fixed part. On the moving plane it scales squared norms by three. Consequently M and 3M* both have minimum at least four, using the minimum of √3 K*. By the rank-two Hermite constant squared 4/3 each has determinant at least 12. The product of their determinants is only 81. This proves the exclusion of k=1.

For an outer multiplier g of order six the traces of (g²,g³,g) on K must be

    (12−3k, p−q+d₁−d₂+2(r−s), p−q+d₁−d₂−r+s).

Its action on K can have any order dividing six. The complete list of 46 possible trace triples on Coxeter–Todd is in the last line of tables.log. Testing membership gives the last row of the count table.

## Certifying the Coxeter–Todd trace list

The input ct.g contains a Gram matrix B and three candidate generators from the saved CTcosets.json and CTaut.json. The checker verifies positivity, determinant, integrality and evenness of B and the scaled dual, and enumerates their vectors through squared length four. Both have 756 such nonzero vectors, all of norm four. The same rank-12 identification applies.

The three isometries generate a permutation group H on all 756 minimal vectors. The shell contains the standard basis and hence this action is faithful. To verify completeness, fix basis vectors in the order 1,2,3,5,4,6,7,8,9,10,11,12. Any possible image of the next basis vector under the pointwise stabilizer preserves its pairings with earlier vectors. It must also preserve the multiset of simultaneous pairings of the enlarged tuple with the full shell. Whenever the first test leaves extra images, the second test removes them. The resulting sets agree with the corresponding H-orbits at every step. Their sizes are 756,2,270,24,1,1,2,1,2,1,2,1. The final stabilizer fixes a basis, proving H is the full automorphism group of order 78,382,080. The GAP script takes one representative of each conjugacy class whose order divides six and computes the three traces in the original integral representation.
