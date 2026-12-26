# Automorphism groups containing a 43-cycle

Assume the rank-84, minimum-16, integral 3-modular target. Use the earlier certificates two84.md, prime-orders84.md and sextic43.md for parity, prime orders, fixed ranks at 43, the Sylow-7 bound and the exclusion of the faithful C₄₃:C₇. Write G=Aut(L) and suppose x ∈ G has order 43. The following deductions use the new dicyclic exclusion in README.md. The last section uses the classification of finite simple groups and can be omitted if G is known to be solvable.

* P=⟨x⟩ is normal in G.
* Its centralizer C is cyclic of order 86, 172 or 258. The last two possibilities require full cyclotomic structures of conductors 172 or 129.
* G/C has order dividing 6. In particular 7 and 11 cannot occur together with 43. If the image has order divisible by three then G contains the split C₄₃:C₃. No element of order nine can induce order three on P.

## The normalizer

The number of minimal vectors is divisible by 43 only once, and every element of order 43 is fixed-point-free. Thus a Sylow 43-subgroup acts freely on the shell and has order 43. The rational representation is a plane over K=ℚ(ζ₄₃). No element of order 7 or 11 commutes with x, since the nontrivial eigenvalue of such an element has degree 6 or 10 over K by the coprime conductors. The normalizer quotient N(P)/C embeds in a cyclic group of order 42. A factor seven would give a subgroup C₄₃:C₇ because C has order prime to seven. This was excluded in sextic43.md.

Every involution or element of order three in C acts without nonzero fixed vectors. Otherwise the fixed space is one-dimensional over K. Its lattice has determinant a unit at 43 since the averaging projection is integral at 43 and L is unimodular there. But on a K-line the determinant of an invariant form is 43^41 times a rational square, by writing it as the trace of a Hermitian form. Thus the sole involution in C is −I.

The 42-dimensional spaces 3L*/3L and L/3L* are irreducible under x, because Φ₄₃(x)=0 and 3 has order 42 modulo 43. The centralizer acts on each by scalars in 𝔽_{3^42}. The kernel of their combined action is a 3-group, since it acts unipotently modulo 3 and reduction modulo 3 is injective on a finite subgroup of GL₈₄(ℤ) by Minkowski's lemma. Thus a Sylow 2-subgroup of C is abelian, hence cyclic by uniqueness of the involution. This rules out Q₈ immediately. An element of order eight or nine would require a primitive root of degree 4 or 6 over K. The Sylow 3-subgroup is normal since it equals the preceding kernel, and has order at most three. Indeed it has exponent dividing three and cannot contain C₃², since a complex weight of that group would have nontrivial kernel, violating fixed-point-freeness. A larger 3-group of exponent three would have a central element of order three and an independent commuting element of that order.

If both 4 and 3 occur in C, their generating elements cannot commute since a primitive twelfth root has degree four over K. A generator of order four must therefore invert the normal subgroup of order three and square to −I. This gives precisely the action excluded in README.md. All remaining centralizers are as stated.

If an order-nine t induces an order-three action on P, then t³ acts fixed-point-freely. The algebra ℚ[x,t³] is E=ℚ(ζ₄₃,ζ₃) on a line, so t is aσ with σ of order three fixing ζ₃. Then N_{E/E^σ}(a)=ζ₃ after choosing the generator appropriately. Above 43 the extension is totally ramified of degree three with residue field 𝔽₄₃, since 43 splits in ℚ(ζ₃). A unit norm reduces to a cube whereas the order-three element lies outside the cube subgroup of order 14. This excludes the lift. Since the 3-part of C has order at most three, a nontrivial 3-part of the normalizer image therefore gives a split action.

## Normality in the solvable radical

An abelian subgroup normalized by x is centralized by x. In fact any orbit of size 43 on the complex weight spaces would yield a nonzero fixed vector, by summing the 43 translates of a vector from one of those spaces.

More generally x centralizes every p-subgroup it normalizes for p ≠ 43. Suppose H is a minimal counterexample. Then x centralizes the Frattini subgroup Φ(H), and acts nontrivially on V=H/Φ(H) by the Burnside basis theorem on coprime automorphisms. Every proper invariant subspace lifts to a proper invariant subgroup, so V is irreducible as an 𝔽_p⟨x⟩-module by semisimplicity. Consequently [H,x]=H. Since x centralizes Φ(H), conjugation by h and by xhx⁻¹ agree on Φ(H) for every h in H. Hence Φ(H) is central in H.

The group H is nonabelian by the earlier observation. Choose a complex irreducible constituent detecting its commutator subgroup. The central character on Φ(H) composed with the commutator pairing gives a nonzero alternating form on V with values in the pth roots of unity. Its radical is x-invariant, hence zero. Its irreducible character vanishes off Φ(H), since conjugation can multiply the trace by a nonidentity scalar. Orthogonality then gives degree squared equal to |V|. For p=2,3,7,11 the orders of p modulo 43 are 14,42,6,7. Thus this degree is at least 2⁷, 3²¹, 7³ or 11^(7/2) respectively, always exceeding 84.

Let R be the solvable radical of G. If x belongs to R, then it centralizes every non-43 Sylow subgroup of the Fitting subgroup F(R). It also centralizes the 43-part, trivial or P. The Fitting subgroup of a finite solvable group is self-centralizing, so x belongs to F(R). Its Sylow 43-subgroup is characteristic in F(R), proving normality in G. This already suffices when G is solvable.

## The nonsolvable case via CFSG

Here we invoke the classification of finite simple groups with their standard orders and outer automorphism groups. The only possible nonabelian simple factors given the prime set {2,3,7,11,43} and the bound 7³ ∤ |G| are PSL₂(7), PSL₂(8), PSU₃(3), PSL₂(43). The following details justify the short list.

Alternating and sporadic simple groups have order divisible by five. In Lie type exclude all order formulas containing q⁴−1, since the defining characteristic cannot be five and these factors of five survive passage to the simple group. For the linear and unitary series this follows also when the center has order divisible by five, since in that case every factor qⁱ−(±1)ⁱ contributes five and the center removes at most the factor from q∓1. Suzuki groups have 5 dividing q²+1. The Tits group has a factor five. The Ree groups ²G₂(3ᵃ) for odd a≥3 have factors 3ᵃ−1 and 3^(3a)+1. By Zsigmondy's theorem they require primes of orders a and 6a for base 3. The available orders 1,6,5,42 do not allow both.

The remaining series A₁, A₂, ²A₂, G₂, ³D₄ require the prime divisors of q²−1 apart from possible center factors of two or three. For q=pᵃ, p=11 is impossible by five, and for p=2,3,7,43 the exponent a must be odd for the same reason. If a>1, primitive divisors of pᵃ−1 and p^(2a)−1 require orders a and 2a except at (p,a)=(2,3). The available orders modulo the other primes in the set are respectively

    p=2    2,3,10,14
    p=3    1,6,5,42
    p=7    1,10,6
    p=43   1,2.

No pair qualifies. Thus q=2,3,7,8,43. For A₂ the factors q³−1 exclude q=3,7,8,43 by 13,19,73,631 respectively. For ²A₂ the factors q³+1 exclude q=8,43 by 19 and 13, and q=7 needs 7³. G₂ and ³D₄ require q⁶−1, excluding all these q except 2. The remaining ³D₄(2) has factor 13. The small simple exceptions and coincidences give PSL₃(2)≅PSL₂(7), G₂(2)′≅PSU₃(3) and ²G₂(3)′≅PSL₂(8).

A PSL₂(43) section would give a C₄₃:C₇ section by the triangular subgroup. Take H≤G mapping onto this semidirect product and a Sylow 43-subgroup P′ of H. It maps isomorphically to the normal subgroup of order 43. By conjugacy of Sylow subgroups in the inverse image of that normal subgroup, N_H(P′) maps onto the semidirect product. This contradicts the normalizer restriction already proved.

The quotient G/R embeds in the automorphism group of its socle, a direct product of nonabelian simple groups, since its solvable radical is trivial. There are at most two factors by the Sylow-7 bound. The outer automorphism groups of the three remaining simple groups have orders 2,3,2. Neither these, the factors themselves, nor their permutations introduce a factor 43. Therefore x lies in R as required.
