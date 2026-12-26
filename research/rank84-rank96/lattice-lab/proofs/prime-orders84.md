# A prime-order obstruction for the rank-84 target

Let L be an even 3-modular lattice of rank 84 with minimum 16. **Its only possible prime orders of isometries are 2, 3, 7, 11 and 43.** The argument excluding 5 uses both the fixed and moving parts. An isometry of order 7 either acts freely on the whole nonzero space or has fixed lattice of rank 12 with Gram matrix divisible by 7. In particular no order-seven element fixes a vector of norm 16.

Run check_primes84.py from this directory using Python 3.10 or later. It calculates with integers and fractions throughout, including the eta multipliers and ranks. The reduction modulo twice a lattice is the obstruction of Kubischta and Teixeira, arXiv:2612.22402. We apply it to a fixed lattice for which only the theta coefficients are forced. We do not assume that this fixed lattice is strongly modular.

## Geometric input

Use the notation of fixed-spaces.md for the prime p≥5, fixed lattice F and moving lattice Z. For a part T of rank 2k write det T = 3^a p^s. Let T_d denote the partial dual at d, scaled by √d, for d dividing 3p. Equivalently

    T_d = √d (T* ∩ (1/d)T).

The discriminant groups are elementary at both primes, so these are even lattices. At 3 the eigenspaces split integrally. At p the projection index for T and its primitive complement is p^s. Consequently T₃ is the corresponding part of √3 L*, and all four lattices T, T₃, T_p and T_{3p} are permuted up to isometry by the scaled partial dual operations. In particular

    min T ≥ 16,     min T₃ ≥ 16,     min T_p ≥ 16/p,     min T_{3p} ≥ 16/p.

For the last two bounds use √p T_p ⊂ T and the analogous inclusion for T₃. We may replace a by 2k−a in the screening step by switching L with √3 L*.

For T=Z the last two bounds improve to **8(p−1)**. In fact if y belongs to Z* ∩ (1/p)Z, then (1−σ)y belongs to Z. Locally at p, Z* is the projection of the unimodular lattice and the assertion follows from unimodular gluing. Elsewhere y is integral in Z. Hence for y nonzero every (1−σ^i)y, 1≤i<p, has squared norm at least 16. Summing gives 2p (y,y) ≥ 16(p−1). Apply this also to Z₃.

The preliminary Hermite, parity and residue degree bounds are recomputed using check_fixed.py for all primes through 85. The only primes ≥5 initially possible are 5, 7, 11, 43. For 11 the fixed rank is 4 and s=4, and 43 must act without fixed vectors. For 7 the nonzero possibility has rank 12 and s=10 or 12. When s=12, division of the Gram matrix by 7 gives an even lattice. The 3-exponent is 0, 6 or 12, and the endpoints would give an even unimodular lattice of rank 12 after the corresponding division, impossible.

## Four expansions

Write N=3p. The theta series of T has weight k on Γ₀(N) and quadratic character given by 3^a p^s in all cases used, where k and a are even. The four series use q = exp(2πiz) and count norm 2j at index j. In the computations the dimension is 2k at level 15, and 16 at level 21 for weight 6 and trivial character. These follow from the usual dimension formula. Both levels have four cusps. Level 15 has no elliptic points and index 24. Level 21 has index 32 and two elliptic points of order three.

For d>1 dividing N let u=N/d and select D with dD ≡ 1 mod u, taking D=0 if u=1. Put B=(dD−1)/u. Use the normalized weight-k slash operation for

    W_d = [[d, B], [N, dD]],        det W_d = d.

After scaling by the product of ℓ^((a_ℓ−k)/2) over primes ℓ dividing d, with a₃=a and a_p=s, the transform of θ_T is θ_{T_d} times a sign. For d=N the sign is (−1)^(k/2). For d=3,p the checker allows both signs independently.

To verify the normalization, (d z+B)/(N z+dD)=1/u−1/(u(Nz+dD)). Group the theta sum modulo uT and apply Poisson summation to each coset. The resulting finite factor for y in T* is the sum over x in T/uT of

    exp(2πi ((x,x)/2+(x,y))/u).

For u prime it vanishes unless y is integral in T at u, by summation over the radical. That condition means y belongs to T* ∩ (1/d)T. Completing the square with dD y cancels the remaining constant phase of the transformed Gaussian. The Gauss sum at zero has absolute value u^(k+a_u/2) and is real in every case used. Indeed the nondegenerate dimension is 2k−a_u, even when u is 3 or 7, and the one-dimensional Gauss sum at 5 is real. The Poisson prefactor is i^(−k)d^(k/2)u^(−k)/√det T. For u=1 the finite sum is 1. These give precisely the stated scalings and signs.

## Exact bases and linear checks

The verifier uses products of η(vz) to integral powers b_v with v=1,3,p,3p. Put v'=vd/gcd(v,d)². At the cusp represented by W_d the initial order is ∑ v' b_v /24. Enumerating the four nonnegative integral orders with total k(p+1)/3 and solving for b_v yields the candidate eta quotients. The code checks their weight, exponent parities giving the required character, and all cusp orders. These imply the two standard eta-quotient congruences at infinity and zero. A full independent set of products is found in each space using rational row reduction of initial coefficients.

For reproducibility, with g=gcd(v,d), the matrix of the argument v W_d z factors as a determinant-one integral matrix times diag(g v',g). Its upper left, lower left and lower right entries are g, C=N/(g v') and E=dD/g respectively. The multiplier power of exp(πi) for η is

    (g+E)/(12C) − s(E,C) − 1/4,

where s is the Dedekind sum. Also the square-root factor contributes g^(−1/2) after the common linear factor is removed. Multiplying over v and including the slash and partial-dual normalizations gives the exact transforms in theta_imgs. No numerical recognition of a modular form or multiplier is used.

For the fixed lattice at 5 the checker specifies the initial coefficients up to but excluding indices (8,8,2,2), including constant 1 in each expansion. At 7 the cutoffs are (8,8,1,1). For the moving lattice used at 5 they are (8,8,16,16). Row reduction leaves free variables that are actual further coefficients, hence nonnegative. Inconsistency or an always-negative coefficient excludes the case.

## Consequences at 7 and 5

At 7, rank 12, s=10 and a=6, the coefficient at norm 2 of F₇ would be −6. This leaves only s=12 in nonzero rank. Every norm then is divisible by 7. It follows directly that a Sylow 7-subgroup acts freely on the minimal shell. Its order divides 119,421,161,244, which is divisible by 49 and not 343. This supersedes the need for the separate binary Hermitian calculation for that bound.

At 5 the preliminary fixed-space list, with a replaced by the smaller 3-exponent, is

| Rank | (s,a) |
|---|---|
| 12 | (10,6), (12,6) |
| 16 | (13,6), (15,2), (15,6) |
| 20 | (12,10), (14,10), (16,6), (16,10) |
| 24 | (15,10) |
| 28 | (12,14), (14,14) |
| 32 | (13,14) |
| 36 | (12,18) |

If s is the full rank, every norm in F is divisible by 5. But the minimal shell of L has cardinality 4 mod 5 and therefore contains a fixed vector. The checker also obtains that cardinality directly from the extremal 3-modular expansion in θ_A₂ and (η η₃)⁶.

Up to rank 32, the four-series test leaves only rank 28, s=a=14. The variables in order are the coefficients at indices 2,3,4,5, two at each index for F₅ and F₁₅. The sum of the two coefficients at index 6 has constant zero and multipliers

    −351, −351, −104, −104, −27, −27, −6, −6.

Therefore all the variables vanish. At indices 9,11,13,15 of F we get 38,976, 4,826,304, 41,840,064 and 273,732,480. Up to sign, vectors of norm strictly below 32 represent distinct classes modulo 2F. Otherwise their nonzero half-sum and half-difference would both have norm at least 16, contrary to the parallelogram identity. The vectors at the four odd indices have value one under (x,x)/2 mod 2. This is a nondegenerate quadratic form on F/2F since det F is odd. The number of classes with that value is at most 2²⁷+2¹³. The four counts sum to 320,437,824, exceeding the bound 2²⁸+2¹⁴ = 268,451,840 on vectors.

Finally fixed rank 36 would give a moving lattice of rank 48 with 3-exponent 24 and s=12. Using the improved lower bounds for the moving part leaves one free coefficient t, the count of norm 16 in Z. The two counts of norm 32 in Z₅ and Z₁₅ would be

    75,113,226 − t,        −78,628,278 + t.

Their sum is −3,515,052. This eliminates the last case at 5.
