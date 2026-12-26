# An order-three normalizer at conductor 172

Let L be an integral positive definite rank-84 lattice of determinant 3^42. Suppose it admits an automorphism of order 172 whose characteristic polynomial is Φ₁₇₂ and an automorphism of order three that normalizes the order-172 group and acts nontrivially on its order-43 subgroup. Then L has a vector of squared norm at most 14.

Run `python3 -B verify172.py` in this directory. The checker uses standard Python integer and fractional arithmetic. It checks four witnesses with squared norms 12,14,14,12. Here is why they cover the stated family.

## The descended ideal problem

Set ζ = ζ₄₃, K = ℚ(ζ,i) and π = 1−ζ. The group H of order three fixes i and acts on ζ by the powers 1,6,36. Write E=K^H and F=E⁺. Complex conjugation is denoted by a bar.

The representation is a K-line, and L is a fractional ideal M in K since ℤ[ζ,i] is its ring of integers. The order-three action is aσ with σ generating H and a of relative norm one. Hilbert 90 allows a change of coordinate making the action σ. The rational bilinear form is Tr_{K/ℚ}(α ūv) by trace duality and the adjoint action, with α totally positive in F by symmetry and σ-invariance. Now M is H-stable.

At 43 there is a unique prime Π=(π) in K with residue degree two, since 43 is inert in ℚ(i). The extension K/E is totally ramified there and unramified elsewhere. Thus M=Π^j I O_K for some fractional ideal I of E and j defined modulo three. The different of K is (2)Π^41 by the coprime conductors. The different of E is (2)𝔭^13 for 𝔭 below Π, by the relative tame different formula.

The ideal (α)M M̄ Diff_K is integral of norm 3^42. The prime 3 has order 42 modulo 43, hence two primes above it in K, each of residue degree 42 and fixed by conjugation, since 3^21 induces conjugation on both ζ and i. The determinant ideal is one of those primes. The two choices are equivalent by applying a Galois automorphism interchanging them. At 43 one gets 2j+41≡0 mod 3, so we set j=−1. Taking the ideal identity down to E gives

    (α) I Ī Diff_E = 𝔮,

where 𝔮 is the selected prime over three of norm 3^14. Set δ=∑_{j=1}^{42} (j|43) ζʲ. The quadratic Gauss sum has δ²=−43. Write s=−iδ, a square root of 43 in F. Take

    𝔮 = (13+2s),       α₀ = (13+2s)/(2s),       I₀ = 𝔭⁻³.

Indeed 13²−43·2² = −3, (s)=𝔭⁷ and |13|<2√43. Thus α₀ is totally positive and this pair satisfies the ideal identity. Its lift is Π⁻¹⁰. Other solutions are obtained by multiplying I₀ by a fractional ideal J of E and α₀ by a totally positive c in F with (c) J J̄ = O_E.

## Relative ideal class arithmetic

Here are details for evaluating the relative class numbers by the standard abelian CM formula (Washington, *Introduction to Cyclotomic Fields*, chapter 4). We need E and its degree-four subfield E₀=ℚ(i,√−43). Write d=3,21 respectively and n=21/d. Each field has four roots of unity, since the only possible extra roots in K would give a primitive 43rd root. Its Hasse unit index is two. The element (1+i)/(59+9s) is a unit because 59²−43·9²=−2 and the numerator and denominator both generate the product of primes over 2 with multiplicity one. Indeed 2 has ramification index two already in ℚ(i) and ℚ(s), and remains so in K. The unit divided by its conjugate is i, a nonsquare among the roots of unity, proving the index by the standard CM unit criterion.

Odd Dirichlet characters in these fields are χ(a)=χ₄(a)^b X^j for a≡3ʲ modulo 43, with b=0,1 and Xⁿ=(−1)^(1−b). Here χ₄ is the odd character modulo four. For each b the checker computes the product of the odd-character factors −B₁,χ by the determinant of multiplication by

    −∑_{a=1, gcd(a,172)=1}^{172} a χ₄(a)^b X^j / 344

modulo Xⁿ−(−1)^(1−b). The denominator includes a factor two, so these are the products of −B₁,χ/2 after removing imprimitive Euler factors. At b=0 the correction divisor is ∏(1−χ(2))=2 because 2 has order 14 modulo 43 and order 14 modulo H, and its image generates the order-2 quotient as well. At b=1 the only imprimitive term is the character χ₄, giving the correction divisor 1−χ₄(43)=2. For E the two corrected products are 1/2 and 43/4. For E₀ they are 1/2 and 1/4. Multiplication by the number of roots of unity and the Hasse index gives h⁻(E)=43 and h⁻(E₀)=1.

The ordinary class norm from E to F is onto. The quadratic extension is CM, so it is disjoint over F from the ordinary Hilbert class field of F. Chebotarev gives split representatives in each ordinary class. The same holds for E₀ over its real subfield. Thus the ordinary norm kernels have orders 43 and 1.

For clarity about the choice of c, write U for the units of F and U⁺ for the totally positive units. The extension E/F is unramified at finite primes. At 43, complex conjugation acts nontrivially on the residue of i, and at 2 it acts nontrivially on the conductor-43 part of E, unramified there. Thus E lies in the narrow Hilbert class field. By reciprocity and Chebotarev the image of the ideal class norm in the narrow class group of F has index two. Indeed norms have trivial Artin symbol in E/F, and each narrow class with trivial symbol has a split prime representative. Since the narrow class number is h(F)[U⁺:U²], its norm kernel has size 86/[U⁺:U²]. Consequently the power of two [U⁺:U²] divides 86. It is at least two because the norm of the above CM unit is not a square in U. Otherwise its ratio to a real unit would have absolute value one at every embedding, hence be a root of unity by Kronecker, contradicting its conjugation quotient. It follows that U⁺ is exactly the group of unit norms. Each ideal class therefore yields at most one rational isometry class for this problem. In detail, after rescaling equivalent ideals to coincide, the remaining ratio of coefficients is a totally positive unit, absorbed by multiplying coordinates by a unit of E.

## A generator of the kernel and Galois orbits

Let P be the prime of E under the substitutions ζ↦6, i↦80 in 𝔽₁₇₃. The three primes above P use ζ↦6ʰ for h in H. We show P/P̄ generates the ordinary norm kernel. If principal, it has a generator of relative norm one by the unit calculation. Multiplying that generator by 173 gives β = ∑_{j=0}^{42}(bⱼ+i cⱼ)ζʲ ∈ O_E with integral coefficients. Modulo 173 it vanishes at every primitive pair of roots except the three lifts of P̄, with ζ↦6⁻ʰ and i↦−80. There it has equal nonzero values since it belongs to E. Finite Fourier inversion on the 43rd roots, allowing arbitrary constant shifts from evaluation at ζ=1, gives

    Aⱼ = ∑_{h∈H} 6^(hj),      bⱼ ≡ m Aⱼ + u,       cⱼ ≡ 80 m Aⱼ + v

modulo 173 with m nonzero. The trace of ββ̄ in K divided by two gives

    ∑_{j<k} ((bⱼ−bₖ)²+(cⱼ−cₖ)²) = 42·173².

The checker minimizes even the least-absolute-residue lower bound over m. It gives 3,358,968, exceeding 1,257,018. Hence J=P/P̄ is a generator.

The decomposition group of 𝔮 in E is generated by Frobenius at three and has order 14. It fixes s and acts faithfully on the kernel. Conjugation acts by inversion. An order-seven stabilizer would make the norm to E₀ extend back to the seventh power of the generator, impossible because the norm has trivial relative norm and h⁻(E₀)=1. The order-14 image on exponents modulo 43 is exactly the cubes. Applying these Galois automorphisms preserves the trace and α₀, and fixes the prime at 43. The checker confirms that k=0,1,3,7 cover the orbits of all 43 powers of J.

## Exact witnesses

The two vectors of 42 coefficients in each w172-k.json specify polynomials A,B. The witness is

    (A(ζ)+i B(ζ))/(173ᵏ π¹⁰) in Π⁻¹⁰ Jᵏ O_K.

Membership is checked by Hensel lifting the pair (6,80) and evaluating at all 84 primitive pairs over 173. The numerator has valuation at least 2k over P and at least k everywhere else over 173 except over P̄, where no divisibility is required. Other denominators are exactly those allowed at 43.

Use cyclic convolution in the 43rd roots, Tr_{ℚ(ζ)/ℚ}(ζʲ)=43[43 divides j]−1, and 43/π=∑_{j=0}^{42}(42−j)ζʲ. For x+iy with x,y in ℚ(ζ), the squared norm from α₀ is

    Tr_{ℚ(ζ)/ℚ}(2x x̄ + 2y ȳ − (26/43)δ y x̄).

This follows by tracing out i and using that δ is purely imaginary. The four values are explicit upper bounds on minima.
