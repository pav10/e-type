# Prime orders in a rank-96 unimodular lattice of minimum 10

The theta and fixed-space tests in this note imply that such a lattice is even and the only possible prime orders of isometries are **2, 3, 5, 7, 13, 17**. Elements of order 13 or 17 must be fixed-point-free. In particular the Sylow 13- and 17-subgroups have order at most 13 and 17 respectively. The second assertion also follows from the abelian character decomposition, since an elementary abelian group of rank two cannot act freely on a nonzero rational space and a cyclic group of order p² would need dimension at least p(p−1).

These are necessary conditions. The calculations use the usual theta and shadow identities for unimodular lattices, the prime-level modular form dimension formula, and the design property proved below. The programs check_theta96.py, check_primes96.py and check_nineteen.py use only Python integers and rational numbers.

## Parity

Assume first that L is odd. Use the variable q = exp(πiz) here, so exponents are squared norms. Write Δ₈ = θ₂⁴θ₄⁴/16. The unimodular and shadow expansions are

    θ_L = ∑ aⱼ θ₃^(96−8j) Δ₈^j
    θ_S = ∑ (−1)^j aⱼ 16^(−j) θ₂^(96−8j) θ₄(q²)^(8j)

for j from 0 to 12. The constant and vanishing coefficients through q⁹ in the first expansion determine a₀,…,a₉. The shadow is a coset of L and does not contain zero. It has even norms by the expansion. It can contain at most one opposite pair of norm below 5. Indeed for two different pairs the sum and difference of representatives would both be nonzero lattice vectors, while their squared norms sum to at most 16. Thus the numbers at norms 2 and 4 are (0,0), (2,0) or (0,2). Together with the constant term these determine the remaining three parameters. The shadow coefficient at norm 8 is respectively −50,145,600, −48,238,912 or −50,125,200. This excludes odd L.

## Fixed and moving spaces

Now use q = exp(2πiz), so the coefficient at index i counts norm 2i. For an isometry σ of odd prime order p use F for its fixed lattice, N for its perpendicular lattice and r for the rank of F. By the projection and determinant argument in odd-multiplicity.md,

    m = (96−r)/(p−1),   det F = det N = p^s,   s ≡ m mod 2,   0 ≤ s ≤ min(r,m).

Both discriminant groups are killed by p and (1−σ)N* is contained in N. Write T' = √p T* for the scaled dual of either part T. This is even integral since p is odd. For y nonzero in N* every (1−σ^i)y for 1 ≤ i < p has norm at least 10, and the sum of their norms is 2p (y,y). Thus min N' ≥ 5(p−1).

On the smaller positive-dimensional part, of dimension d, require 10^d ≤ γ_d^d p^s. Use the exact Hermite constants through dimension eight and the bound (2/π)^d ((d/2+1)!)² for γ_d^d thereafter. We can stop at p=97 by degree. For p≥11 the complete list after this step is

| p | (r,s) |
|---|---|
| 11 | (16,8), (6,5) |
| 13 | (12,7), (0,0) |
| 17 | (0,0) |
| 19 | (6,5) |

## The six-dimensional cases

If r=6 and s=5, the even lattice F' has determinant p. The positive even binary lattice C with Gram matrix [[2,1],[1,(p+1)/2]] also has determinant p. Their discriminant forms are opposite. Indeed they are cyclic of odd prime order and have Gauss sums with opposite arguments by Milgram's formula in ranks six and two. The two possibilities on a cyclic group of prime order are distinguished by that Gauss sum. Gluing along an anti-isometry gives an even unimodular rank-eight lattice, hence E₈, in which F' is the full orthogonal complement of C.

Fix the norm-two generator u of C by root transitivity in E₈. For its partner v of norm h=(p+1)/2 with (u,v)=1, project a root z onto the complement. The projection lies in (F')*. With a=(u,z), b=(v,z) its norm multiplied by p equals

    2p − h a² + 2ab − 2b².

This is a norm in F. The ordinary doubled coordinates of E₈ have all entries of the same parity and sum divisible by four. Enumerating them gives 1,512 choices of v at 11 and 5,544 at 19. At 11 a root gives norm 4 in every case. At 19 the least positive norm from these projections is 4 for 1,512 choices and 6 for 4,032. All are too small.

## The modular form tests

For T of rank 2k and determinant p^s in this calculation, its theta series lies in M_k(Γ₀(p),χ_p^s), with χ_p the quadratic character. The Fricke operator used here is

    W f(z) = (√p z/i)^(−k) f(−1/(p z)).

Poisson summation gives θ_T' = p^((s−k)/2) W θ_T. The verifier generates a basis and its exact Fricke images. The dimension is

    1 + (k−1)(p+1)/12 + c₄ ∑_{x²+1=0} χ_p(x)^s + c₃ ∑_{x²+x+1=0} χ_p(x)^s

where the roots are in the prime field, c₄ is selected from (1/4,0,−1/4,0) by k mod 4 and c₃ from (1/3,0,−1/3) by k mod 3. All weights used are at least four. For the generators, E₄ and E₆ go to p² E₄(pz) and −p³ E₆(pz), with inverse rules for the dilates. A holomorphic eta quotient η(z)^a η(pz)^b goes to p^((a−b)/4) times the quotient with the two exponents exchanged. Its weight is (a+b)/2 and character χ_p^b when the usual congruences a+pb ≡ b+pa ≡ 0 mod 24 hold. Nonnegative cusp orders are checked. At 7 or 11 the theta series of the binary lattice C above is another generator, fixed by W.

At 11 in rank 16, let x and y denote the counts at norms two and four of F'. The space has dimension eight. Prescribing the constant terms, the four zero coefficients of F and these two counts gives the following coefficient at norm 12 in F.

    −6000 − 2662 x − 363 y

This is impossible. At 13 in rank 12 the same calculation in another eight-dimensional space gives counts at norms 10, 12 and 14 of F equal to

    546 + 143 x + 13 y,     416 − 260 x − 39 y,     156 − 169 x.

Consequently x=0 and exactly 156 vectors in F have norm 14. This unusually small shell enables the next test.

## The rank obstruction at 13

Every positive shell of L is an 11-design. Indeed for a homogeneous harmonic polynomial of positive even degree j ≤ 10 the weighted theta series is a modular form of level one and weight 48+j vanishing to order at least five at infinity. By the valence bound it is zero. Odd degrees vanish by negation.

Write X for the norm-14 shell of L. Its size K = 4,164,608,980,546,560,000 follows by cancelling the first four positive coefficients in the basis E₄^(12−3j) Δ^j, 0 ≤ j ≤ 4. In particular K is divisible by 13 exactly once. The scalar

    c = K · 14⁵ / (96·98·100·102·104)

is integral and nonzero modulo 13.

The form on F modulo 13 has rank 12−7=5, by the elementary discriminant group. Take five integral vectors uᵢ in F giving a nondegenerate diagonal form modulo 13. After changing the basis modulo 13, the diagonal entries can be 1,1,1,1,d with d either 1 or 2. These are the two possible square classes. For every degree-five multi-index a in five variables define

    v_a(x) = ∏ (uᵢ,x)^aᵢ,        M_{ab} = ∑_{x∈X} v_a(x) v_b(x).

There are 126 such indices. The degree-ten spherical moment formula gives M as c times a sum over pairings of the ten arguments, each summand a product of five inner products. Reducing modulo 13 kills off-diagonal pairings. An entry vanishes if any tᵢ = aᵢ+bᵢ is odd. Otherwise it equals

    c ∏ (tᵢ−1)!! dᵢ^(tᵢ/2)  mod 13.

The verifier performs row reduction over the prime field for both choices of d. Both ranks are **91**.

On the other hand every uᵢ is fixed, so v(x) is constant on σ-orbits. All orbits of length 13 contribute zero modulo 13. Only the 156 fixed vectors remain, and opposite vectors have identical outer products. Thus the rank is at most **78**. This contradiction excludes (r,s)=(12,7).

## Smaller odd primes

The same theta tests on both F and N give the following upper lists of possible types. The fixed-point-free case is included for all three primes.

| p | Remaining nonzero (r,s) |
|---|---|
| 3 | (48,24), (42,27), (36,28), (36,30), (32,32), (30,29), (24,24) |
| 5 | (32,16), (28,17), (24,16), (24,18), (20,17), (20,19), (16,16), (8,8) |
| 7 | (24,12), (18,13) |

For reproducibility, check_primes96.py uses bases with successive distinct initial orders. For p=3 take the monomials of degree floor(k/3) in η⁹/η₃³ and its swap, times the A₂ theta series to the power k mod 3. For p=5 take degree k/2 in η⁵/η₅ and its swap. For p=7 the weights are multiples of three. Use η⁷/η₇ and its swap, with at most one factor η³η₇³ to fill odd initial orders. Here ηₚ means η(pz). In each case the forms have the required character and their number agrees with the displayed dimension formula. The first five coefficients of each original series and the first one or 5(p−1)/2 of its partner are prescribed, including the constant term. Remaining parameters are selected from actual coefficients, hence are nonnegative. The checker rejects inconsistent systems and negative coefficients whose parameter multipliers are all nonpositive. When s equals the dimension of the part, its scaled dual is even unimodular, so that dimension must be divisible by eight.

### Final restriction at 7

In fixed rank 24 with s=12 the coefficient at index 4 of F' is −1040 x₁ − 150 x₂ − 16 x₃, where the xᵢ are its coefficients at indices 1,2,3. Hence all three vanish. The coefficients at indices 5,7,9 of F now sum to 25,280,640. The same parity argument modulo 2F as in prime-orders84.md bounds this sum by 2²⁴+2¹² = 16,781,312. Therefore the only nonzero case at 7 is **(18,13)**.

In particular the Sylow 7-subgroup has order at most seven. For an elementary abelian group of order 49 let r be its common fixed dimension and b the number of cyclic subgroups having fixed dimension 18. Rational character decomposition gives 96+7r=18b, with r divisible by six and 0≤b≤8. These conditions are incompatible. A cyclic group of order 49 would have cyclotomic multiplicity divisible by seven on restriction to the subgroup of order seven, whereas the two possible multiplicities are 13 and 16.
