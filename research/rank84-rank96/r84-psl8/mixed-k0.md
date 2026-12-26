# Two mixed PSL₂(8) characters with no trivial translation weight

Assume an integral 3-modular lattice L of rank 84 and minimum 16 in the squared-length convention. In the notation of mixed8.md the two characters (0,3,3,0,0) and (0,6,2,0,0) are impossible. This argument uses the base group alone. Run `python3 -B compressions.py` and `python3 -B classify.py` with standard Python and assertions enabled.

## Compression to one translation weight

Let U be the translations u(t) with upper right entry t in 𝔽₈. Put d(a)=diag(a,a⁻¹) and let w exchange the two coordinates. Each involution has trace −12. By the seven-block argument of cyclic-blocks84.md, the nontrivial U-weights V_b for the characters (−1)^Tr(bt) are mutually orthogonal, each of rank twelve, with primitive intersections 2A_b. Each A_b is even of minimum four and determinant 3⁶. Here 2 scales vectors, and Tr denotes the absolute trace of 𝔽₈. There is no trivial weight. Identify the blocks by d(a) taking V_1 to V_{a⁻²}. Write A=A_1.

Let e project onto V_1. The operator 4e is the sum of translations in the kernel of the corresponding character, so 4e preserves L. The compression

    T_b = 4e w d(b⁻¹) restricted to V_1

is integral on A since 4e w d(b⁻¹) preserves 2A after projection. It is self-adjoint since w d(b⁻¹) is an involution. The coordinate of w(2v) in block V_{b²}, transported back by d(b⁻¹)⁻¹, equals T_b v/2 for v∈A.

For completeness, the character data used here follow from the base table in table8.txt. Each of the four complex degree-seven characters has value −1 on involutions and restricts to U as the sum of the seven nontrivial characters. These multiplicities also follow directly from transitivity of the diagonal torus on those seven characters and nontriviality of U on a faithful simple module. Thus its V_1 line is one-dimensional. Compression acts on this line by the scalar given by its trace, namely

    (1/2) ∑_{s∈𝔽₈} (−1)^Tr(bs) χ(g_s),

where g_s = w d(b⁻¹) u(bs) has matrix trace s. In particular each T_b acts on each corresponding multiplicity space by a scalar.

Choose an element z of order nine in 𝔽₆₄ and put β=z+z⁻¹. Then β³+β=1. For s=0,1,β,β²,β⁴ the orders are respectively 2,3,9,9,9. The other three nonzero traces give order seven. These statements follow by pairing inverse eigenvalues in the split torus of order seven and in the nonsplit torus of order nine. All degree-seven characters vanish at order seven. The rational degree-seven character takes values −2 and 1 at orders three and nine. Each of the three conjugate degree-seven characters takes value 1 at order three. At traces β,β²,β⁴ its values are −ξ₁,−ξ₂,−ξ₄ for a suitable primitive complex ninth root ζ and ξ_j=ζʲ+ζ⁻ʲ.

To check this last description, restrict to the nonsplit torus C₉. All elements are conjugate to their inverses. Every regular semisimple class of order three or nine has size 56, and there are 63 involutions. Ordinary character orthogonality gives the sum of squared absolute values at the three order-nine classes as (504−49−63−56)/56=6. Thus the inner product of the restricted character with itself is (49+2+2·6)/9=7. Its seven linear constituents are distinct, with three trivial on the subgroup of order three by the value 1 there. The omitted pair is a primitive inverse pair. The displayed values now follow by squaring in the torus.

Write ξ=ξ₁, so ξ³−3ξ+1=0 and ξ₂=ξ²−2, ξ₄=−ξ−ξ₂. On V_1 the two orbit sums give rational orthogonal spaces of dimensions r and 3s. Write M,N for their primitive intersections with A. The Fourier sums, checked by compressions.py, give

| b | on M | on N |
|---|---:|---:|
| 1 | 2 | −1 |
| β | −2 | −ξ |

On N the notation ξ represents an operator with all three conjugate eigenvalues, each with multiplicity s. In particular N is a module over ℤ[ξ]. Every T_b on N is an integral polynomial in ξ, and after reduction modulo two it acts by multiplication by b under ξ↦β. The checker verifies this using Tr(βʲ)=0 for j=1,2,4 and Tr(1)=Tr(β³)=Tr(β⁵)=Tr(β⁶)=1.

## The first exclusion and a forced determinant

The orthogonal projection onto the first space is (T₁+I)/3. Thus A splits over ℤ₂ into M and N. The Gram form of A modulo two is nonsingular alternating, hence both summands have even rank. This excludes r=s=3.

Suppose r=6, s=2. The map T_β+2I maps A into N. On N it acts by 2−ξ of determinant 3² since 2³−3·2+1=3. It follows that A/(M⊥N) has order at most nine, by projecting onto N and reducing modulo N. Its order divides nine. Both M,N have minimum at least four, and their determinants are powers of three. The Hermite constant γ₆⁶=64/3 gives determinant at least 4⁶/(64/3)=192, hence at least 3⁵. Their product is at most 3⁶·9²=3¹⁰. Consequently det M=det N=243.

## An upper bound of eighteen pairs

The space N/2N is a plane over 𝔽₈. Its nonsingular quadratic form q(v)=(v,v)/2 mod 2 admits no totally singular binary 3-space. Indeed such a space would give three hyperbolic planes modulo two. Lift one hyperbolic pair to ℤ₂. The resulting binary Gram matrix has diagonal divisible by four, off-diagonal odd and determinant −1 modulo eight. Split it off orthogonally over ℤ₂ and repeat on its complement. The full determinant would then be −1 modulo eight since odd squares are 1 modulo eight. This contradicts 243≡3.

On each of the nine 𝔽₈-lines the polar form vanishes. All field scalars are self-adjoint, and every scalar is a square, so (v,cv)=(√c v,√c v)=0 modulo two. Thus q restricts to a nonzero binary linear functional on each line. Its three nonzero zeros there have the form x,y,x+y.

These three classes cannot all contain vectors of norm four. Indeed write them as bx₀ for the three nonzero b in an additive hyperplane of 𝔽₈, with x₀ on the given line. Choose a lift v of x₀ to N. The hyperplane has equation Tr(b²t)=0 for some t≠0. The vector

    (1+u(t)) w(2v) ∈ L

is supported in exactly those three blocks indexed by b², with coordinates T_b v reducing to bx₀. If all three classes contained vectors of norm four, subtracting arbitrary vectors from the three primitive 2A blocks would give a vector of norm twelve in L. This contradicts the minimum. Distinct opposite pairs of norm four in N give distinct classes modulo 2N by the parallelogram identity and min N≥4. Hence N contains at most 2·9=18 such pairs.

## A lower bound of nineteen pairs

The following finite argument applies to any even rank-six lattice of determinant 243 and minimum at least four. Choose a basis recursively by taking a shortest primitive vector of the lattice projected orthogonally off the preceding span and lifting it by nearest-plane rounding. Write δ_i for the squared Gram–Schmidt lengths and D_m for their product through m. Then

    δ_{m+1} ≤ γ_{6−m} (243/D_m)^(1/(6−m)),
    norm of lift ≤ δ_{m+1} + (δ₁+⋯+δ_m)/4.

Also δ_{i+1} ≥ 3δ_i/4 by lifting in the two consecutive projected directions, as a lift in the preceding projection can cost at most δ_i/4. We use γ_j^j = 1,4/3,2,4,8,64/3 for j=1,…,6. The Hermite bounds give D_m≥4,12,32,64,128 for m=1,…,5.

All six basis norms can be taken equal to four. The first follows immediately from the rank-six bound and evenness. For m=1,2,3 the displayed bound with the indicated lower bounds on D_m and δ_i≤4 for the earlier vectors is strictly below six. For m=4 use 64≤D₄≤256 and ∑δ_i≤12+D₄/64, giving an upper bound

    18/√D₄ + 3 + D₄/256 < 6.

For m=5 the successive projection inequality gives δ₆≥4(3/4)⁵=243/256, hence D₅≤256. All five earlier δ_i lie between one and four, and ∑δ_i≤13+D₅/64. The lift bound is

    243/D₅ + 13/4 + D₅/256 < 6.

Both expressions are convex in the indicated determinant and are below six at the endpoints. For either sum bound, maximize the sum with fixed product by pushing pairs of entries to the endpoints 1 or 4 until at most one is interior. In the ranges used the maximizing lists are (4,4,4,D₄/64) and (4,4,4,1,D₅/64). Evenness and the minimum finish the induction.

Thus all off-diagonal entries are among −2,−1,0,1,2 by testing sums and differences. The script classify.py grows principal blocks one row at a time and tests the stated determinant intervals, with final determinant exactly 243. A vector of norm below four on the small coordinate boxes tested discards a candidate. Through rank five the script keeps one representative up to signed permutations. This is safe since extensions run over all last-column entries up to an overall sign and any earlier change of basis by signed permutation transports those possibilities bijectively. In particular the bound D₅≤256 is only needed for the first five vectors together. The terminal check exhibits at least nineteen norm-four pairs or a shorter vector, using coordinates of absolute value at most two. No untested vectors need to be excluded.

| Rank | Extensions after preliminary checks | Retained |
|---:|---:|---:|
| 2 | 3 | 3 |
| 3 | 35 | 12 |
| 4 | 544 | 101 |
| 5 | 5,125 | 684 |
| 6 | 55 | 0 |

This contradicts the upper bound of eighteen and excludes the second mixed case.
