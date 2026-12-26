# Involutions in rank 96

Let L be a unimodular lattice of rank 96 and minimum 10. By prime-orders96.md it is even. Every involution other than −I has trace zero. More precisely its two rational eigenspaces meet L in lattices of rank 48 and determinant 2^s, where s is 42, 44, 46 or 48. If an involution other than −I commutes with a fixed-point-free element of order 5, 7, 13 or 17, only the even case in the table below can occur. At 17 even that case is impossible.

## The three expansions

Take the smaller eigenspace lattice F, of rank r in [1,48]. As for odd primes the two discriminant groups are isomorphic and 2-elementary, by projection. Write det F = 2^s. We have s ≤ r and r−s even because the Gram matrix modulo two is alternating of rank r−s. Set D=2F* ⊂ F. Both F and D have minimum at least 10. If s=r then D=F.

Use q = exp(2πiz). Write X=θ₃(2z), Y=θ₂(2z), Z=θ₄(2z), so X starts with 1+2q and Y with 2q^(1/4). For some coefficients aⱼ,

    θ_F   = ∑ aⱼ X^(r−4j) (Y⁴/16)^j
    θ_D   = 2^((s−r)/2) ∑ aⱼ X^(r−4j) (Z⁴/16)^j
    θ_{w/2+F} = ∑ aⱼ Y^(r−4j) (X⁴/16)^j,

where 0 ≤ j ≤ floor(r/4). For the first formula the level divides four. The multiplier is the same as for X^r since the determinant ratio with 2^r is a rational square. The monomials have this multiplier and successive initial orders j. The valence formula on Γ₀(4), of index six, bounds the order at infinity of a nonzero form by r/4, proving spanning.

The second formula is Poisson summation at the normalized Fricke involution of level four, exchanging Y and Z. To see the last formula translate θ_D by 1/2, then use Fricke again. Translation multiplies the term for 2x with x in F* by (−1)^(2(x,x)). This character is multiplicative since 2(x,y) is integral on F*. It is trivial on F and is given by x ↦ (−1)^(w,x) for some w in F ∩ 2F*, unique modulo 2F. The translated transform is the theta series of w/2+F up to the inverse of the scalar in the second formula. The two Fricke scalars cancel. Equivalently, the theta substitutions exchange X and Z under translation, with the usual eighth-root phase on Y.

## Coefficient restrictions

If w is zero modulo 2F, the third series equals the first, and θ_D has zero coefficients at odd indices. Call this the even case, referring to √2 F*. Otherwise every vector in the third coset doubles to a nonzero vector in D, hence has squared norm at least 10/4. There is at most one opposite pair of squared norm strictly below 5 in that coset. For two different pairs, both the sum and the difference would be nonzero vectors of F, with squared norms summing to less than 20.

The checker imposes these equalities, including both first-series gaps, then uses exact linear elimination. The only free coefficient when the equations are consistent and have a parameter occurs in the third series at squared norm in [10/4,5). Thus it is 0 or 2. The checker tests both choices, nonnegative even integer counts for positive shells, θ_D bounded coefficientwise by θ_F, and the inclusion of the doubled coset in D.

All surviving possibilities have r=48. Write z for the size of the norm-four shell in w/2+F, with z=0 or 2 in the nontrivial coset cases. The shell counts below are in actual squared norms.

| s | Norm 10 in F | Norm 10 in D | Norm 6 in the coset |
|---:|---:|---:|---:|
| 42 | 3,414,528 − 4,096z | 15,552 − 512z | 1,050 |
| 44 | 1,688,064 − 4,096z | 69,504 − 1,024z | 450 |
| 46 | 824,832 − 4,096z | 177,408 − 2,048z | 150 |
| 48 | 393,216 − 4,096z | 393,216 − 4,096z | 0 |

The even case requires s=48. Then F=D, so F/√2 is even unimodular of rank 48 with minimum at least six. F has 52,416,000 vectors of norm 12.

A commuting isometry preserves F, D and the unique character coset. If it acts without fixed vectors and has prime order p, every positive shell size in these three series must be divisible by p. Using the table and the additional norm-12 counts in check_two96.py excludes all the nontrivial coset rows for p=5,7,13,17. The number 52,416,000 is not divisible by 17. In particular the centralizer of an order-17 element has only the central involution −I.
