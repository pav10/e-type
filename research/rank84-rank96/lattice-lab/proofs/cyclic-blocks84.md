# A cyclic permutation of three Coxeter–Todd blocks

Let E be an elementary abelian group of order eight acting on the rank-84 target. Suppose each nonidentity element has trace −12. **No element of order three can normalize E and act nontrivially on it.** This also applies when E is a subgroup of a larger normal elementary abelian group and E itself is not normal in the full symmetry group.

## The seven blocks

Orthogonality of the characters of E gives zero trivial multiplicity and seven rational summands V_i of dimension 12, one per nontrivial character. Each t ≠ 1 fixes the sum of three such spaces, with lattice F_t of rank 36. By two84.md it has determinant 2³⁶ 3¹⁸ and all inner products even.

Let K=L ∩ V_i. Its Gram matrix is divisible by two. At odd primes the decomposition splits, so det K = 2^s 3^a with the 3-part elementary. At 2 the projection is averaging over the order-four kernel of this character, since there is no trivial summand. Thus 4K* ⊂ K locally at 2 and s ≤ 24. The scaled partial dual at 3 is a block of √3 L* and has 3-exponent 12−a. Both minima are at least 16. By the dimension-12 center density bound in fixed-spaces.md,

    16^12 ≤ 4^12 (0.06280)² 2^s 3^min(a,12−a).

It follows that a=6 and s is 23 or 24.

### An exact theta calculation in dimension twelve

The level divides 24. For d=1,3,8,24 use T_d=√d (K* ∩ (1/d)K). The first two minima are at least 16 and the last two at least 8, since √2 T₈ ⊂ K and √2 T₂₄ ⊂ T₃. Use the calculation of prime-orders84.md for W_d with N=24. The radical at u=8 has size 2^s and the quadratic function vanishes on it modulo 8, since the 2-primary exponent divides four. Thus the same argument gives the absolute transform scalar. The checker considers both signs at 3 and 8 and the Fricke sign −1 at 24.

The space of weight six has dimension 24 for s=24 and 22 for s=23. For clarity, Γ₀(24) has index 48, genus one, no elliptic points and eight cusps. For trivial character the degree is 24 by valence. The character for odd s is χ₈, with four cusps having half-integral orders, giving degree 22 after these forced fractional parts are removed. Riemann–Roch gives the dimensions. The supplied eta bases in inputs/eta24-0.json and eta24-1.json are checked for weight, eta congruences, character, all cusp orders and rank in verify24.py. Its rational transformation coefficients include the square roots of the d-parts of det K. The code checks each square root after including the eta factors.

For s=23 the initial gaps and constants are inconsistent. For s=24 all elementary divisors at 2 have valuation two. Thus K=2A, with A integral, and likewise for T₃. Only even q indices can occur in their theta series. Imposing this through index 24 gives a unique solution. For T₈=√2 A and T₂₄=√2 A₃, with A₃=√3 A*, the series begin

    1 + 756 q⁴ + 4032 q⁶ + 20412 q⁸ + …

and all odd indices through 24 vanish. Translation by 1/2 normalizes Γ₀(24), as is seen by conjugating a matrix of the group, since 4 divides 24. The difference with the translated form has trivial character and order above the valence bound 24. Hence the difference vanishes and A is even.

### Identifying the rank-12 lattice

A and A₃ both have minimum 4, determinant 3⁶ and 756 vectors of norm 4. We give the identification using the classification of even unimodular lattices in dimension 24 (Niemeier), to avoid assuming a classification of rank-12 modular lattices or an isometry A ≅ A₃.

By Milgram's formula A has the opposite discriminant form to A₂⁶, where A₂ is the root lattice. Indeed both forms are nonsingular of dimension six over the field of three elements, and the normalized Gauss sum determines the determinant square class. Here the signatures are 12 and −12, congruent mod 8. Glue along this isomorphism to an even unimodular lattice of rank 24.

In A* the 756 vectors of norm 4/3 belong to the 252 discriminant classes corresponding to ternary vectors of weight one or four, since the A₂ cosets have quadratic value 1/3 in each nonzero coordinate. In any such class distinct vectors have pairwise inner products at most −2/3 because their difference lies in A. Positivity of the squared norm of the sum bounds the number by three. Equality in every class follows. The three representatives form a triangle of sum zero. For classes belonging to distinct coordinate axes the triangles are orthogonal. The scalar products are integral by the discriminant pairing, and both sum and difference have norm at least 4/3, so their absolute values are at most 2/3.

The roots of the glued lattice are exactly the A₂ roots and the pairs of norms 2/3 and 4/3 along single axes. Indeed a word of weight two already costs at least 4/3 on the root-lattice side. There are six mutually orthogonal systems, each of rank four with 6+2·3·3=24 roots, hence each of type D₄. The Niemeier lattice with roots D₄⁶ is unique. The Weyl group in each D₄ is transitive on A₂ root subsystems, as can also be seen using roots ±e_i ± e_j. The orthogonal complement A is therefore determined up to isometry. The supplied Gram matrix in inputs/ctchecks.json, a Coxeter–Todd lattice, satisfies these same conditions by verify_ct3.py.

## The three-block code

A nontrivial order-three action on E fixes one nonzero element t and cycles the three nontrivial characters trivial on t. Identify the three blocks using transport by this element of order three. Now

    2 A³ ⊂ F_t ⊂ A³.

For the second inclusion the pairing in F_t with 2A is even, so each projection lies in A* and lies in A at 2. Away from 2 the decomposition already splits. Let V=A/2A with quadratic function q(x)=(x,x)/2 mod 2 and its nonsingular bilinear pairing. The quotient C=F_t/(2A)³ is a self-dual binary code of dimension 18 in V³, by evenness of the pairing and the determinant. For a class x of V let d(x) be its minimum squared norm. The counts checked by enumeration are

| d(x) | 0 | 4 | 6 | 8 |
|---|---:|---:|---:|---:|
| number of classes | 1 | 378 | 2016 | 1701 |

Every nonzero codeword must have sum of the three values at least 16, since representatives can be chosen independently. Thus no word has single support. By duality each projection is onto and a shortening to two coordinates has dimension six. This shortening is a graph between two maximal totally singular subspaces, each with all 63 nonzero classes of minimum 8. Call such a subspace deep. Orthogonality forces the two subspaces meeting at each coordinate to coincide. Cyclic invariance now identifies them all with one deep P, with a common map g on P from a coordinate to its cyclic successor. Adding two consecutive graphs shows g³=1.

Choose a totally singular complement and identify V with P ⊕ P* in hyperbolic coordinates (a,d), so q(a,d)=a·d. In the rest of this argument d denotes a covector. Let X(d) be the set of a for which (a,d) has minimum 4. For nonzero d this has size six as checked below. Orthogonality to the graphs and their dimension give the full code in the form

    coordinate i = (g^i u_i, (g^(−T))^i d),     i = 0,1,2,
    u₀ + u₁ + u₂ = S d.

In fact the graph span has dimension twelve and exactly gives the relation with zero sum for d=0. Self-duality makes S symmetric. If d·Sd=1 one can choose the first two classes to have minimum 4 and the last must have quadratic value one, hence minimum 6. The resulting sum 14 is impossible. Thus S is alternating, and cyclic invariance says g S gᵀ = S. A sum of 12 must be avoided, so for every nonzero d one needs

    S d ∉ X(d) + g² X(g^(−T)d) + g X(gᵀ d).

## Checking the finite enumeration

Run verify_ct3.py. The code determines all 4096 minima from norm at most 8. It enumerates the maximal singular subspaces by projecting onto the first half of a hyperbolic space. For each projected subspace W the vertical part is its annihilator, and the remaining choices are alternating forms on W. This gives 151,470 subspaces, of which 1,944 are deep. Matrices checked to preserve the Gram matrix cover the deep subspaces by two orbits of sizes 324 and 1,620. For each representative the code verifies the supplied hyperbolic coordinates and all 63 sizes of X(d).

For that P, the checker validates changes of coordinates preserving P and all coset minima, then uses their restrictions for conjugation on g. The changes need only preserve the finite data, since they act simultaneously on all three coordinates and preserve existence of a code. The program ctconjugates.cpp keeps full binary matrices as keys, starts with the four rational canonical forms and grows conjugacy orbits. Extra conjugations by a transvection and coordinate cycle reach all possibilities. Coverage is checked against

    1 + |GL₆(2)| (1/60480 + 1/1080 + 1/181440) = 19,109,889.

Indeed the centralizers for nonidentity classes are GL_{6−2k}(2) × GL_k(4), k=1,2,3. There are 194 and 1,728 representatives for the two choices of P. For each, the checker builds the full space of invariant alternating matrices by averaging a basis over the three powers of g in characteristic two. It enforces the displayed avoidance test on that space. If a single forbidden set fills the hyperplane perpendicular to d, that g already fails. All cases fail. This excludes the proposed order-three action.
