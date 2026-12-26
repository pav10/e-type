# The remaining faithful actions of SL₂(17) in dimension 96

**Claim.** A positive definite integral unimodular rank-96 lattice of minimum 10 cannot have an isometry group containing SL₂(17). Here are the remaining cases after sl17.md. The separate quotient group is treated in psl17.md.

## Representations

By prime-orders96.md and two96.md, an element of order 17 has no fixed vectors and the central involution of the group must act by −I. In the ordinary character table of SL₂(17), average the faithful rows over a unipotent subgroup with class weights 1,8,8. The four degree-18 rows have invariants. The remaining rows all have Frobenius–Schur indicator −1. Therefore they occur with even complex multiplicities in a rational module, and multiplicities within each Galois orbit are equal. The three conjugate degree-16 characters of conductor 9 already take all 96 dimensions when present, the case treated in sl17.md. The remaining possibilities are

    Pᵃ ⊕ Qᵇ,       a+b=3,

where P affords twice character 14, and Q twice the sum of characters 12,13 in the GAP table 2.L2(17). Both modules have rational dimension 32. The individual characters of Q have degree 8 and field F = ℚ(√17). Character 14 has degree 16 and rational values. To reproduce the character selection, use the usual character table of SL₂(17) or the commands in sl17-characters.g.

The models are in inputs/mixP.json and inputs/mixQ.json. They can be constructed as signed permutation projections as in mix17.py. The checker directly verifies all 4,896 group elements and their traces. With S,T the images of the usual inversion and unipotent generators in the signed right-coset convention, multiplication on columns reverses the order of the group elements. At orders 1,2,3,6,9,18,17,34 the traces divided by two are

| Model | 1 | 2 | 3 | 6 | 9 | 18 | 17 | 34 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P | 16 | −16 | −2 | 2 | 1 | −1 | −1 | 1 |
| Q | 16 | −16 | −2 | 2 | −2 | 2 | −1 | 1 |

The other traces vanish. Use the displayed Gram G on P and on Q the integral unimodular twist G(17±4√17)/17 of the initial Gram, with the sign and the central operator checked in mixdata.py. Both models are positive and even. P has elementary discriminant of order 17⁴ and already contains vectors of norm 6.

The commutants are totally definite quaternion algebras over ℚ and F. Indeed the indicators force the quaternionic real type and the models realize multiplicity two. Adjoint is canonical conjugation. Let O refer to the integral order in either case. The listed commuting operators give trace Gram determinants 3² and 17⁴ for the form Tr trd(x* y), obtained by dividing the rational matrix trace by 16 or 8. A maximal order has determinant the fourth power of the field discriminant times the square of the norm of the finite reduced discriminant. For P a finite ramified place is necessary by parity. Consequently the displayed orders are maximal, ramified at 3 for P and at no finite prime for Q. In the P case the basis is 1,ω,J,ωJ with ω²+ω+1=0, J²=−1 and Jω=ω²J.

## The local algebra

At a finite prime let Γ be the full integral commutant of O on the reference lattice. At split places this is a matrix algebra over the integers of the center by the matrix units of O. At the ramified place 3 of P it is the endomorphism algebra of a free rank-eight O-module. In each case reduction of Γ modulo the rational prime injects into the endomorphisms of the lattice modulo that prime. Its rational dimension is 256 on P and 128 on Q.

At primes away from 2,3,17 the integral group algebra acts by the product of the full Γ. This follows by matrix coefficient orthogonality after unramified splitting. At 2, verify_mix.py obtains dimension 384 on the joint reduction by a full-rank minor of the list of group matrices. This gives the full product by Nakayama's lemma. At 3 the separate image dimensions 256 and 128 likewise give the two full algebras.

At 3 the combined image is a subdirect product. The largest common quotient of M₈(O₃) on P and M₈(O_{F,3}) on Q is at most M₈(𝔽₉). Indeed O₃ is the division order with uniformizer Π and residue field 𝔽₉, and 3 is inert in F. The two-sided ideals in each matrix order are the powers of its radical. Quotients of length k have the same size on the two sides, but for k≥2 their characteristics are respectively 3^ceil(k/2) and 3^k. Applying the elementary subdirect product lemma to the two projections proves that the image contains both radicals separately.

At 17 split the P commutant by matrix units, writing the lattice as N ⊗ ℤ₁₇² where N has rank 16 and alternating form. Its radical modulo 17 has dimension 2 by the elementary discriminant of P. The group acts inside the parabolic order preserving this radical, whose reduction has dimension 256−2·14=228. On Q the full algebra has reduction of dimension 128 over 𝔽₁₇, including the ramification in the center. The checker finds dimension 356 on the joint reduction. To see equality integrally, apply matrix coefficient orthogonality to the absolutely irreducible degree-16 constituent on N. Multiplying any integral matrix by |SL₂(17)|/16=306 gives an integral linear combination of group elements acting by zero on Q. Thus 17 times the full matrix ring on N is present separately. This gives the entire parabolic order on P, separately from Q, and Nakayama gives the full algebra on Q.

## Multiplicity lattices

For either component write its multiplicity space as a right quaternionic space. The positive invariant form is specified by a positive definite Hermitian matrix there. With multiplicity lattice M and reference lattice B equal to P or Q, the notation M ⊗ B means the lattice of sums of columns (x₁v,…,xₙv) for x in M, v in B, with the entries xᵢ acting through O or its rational span.

Where the full algebra acts, all stable lattices have this form by the matrix units, including at the division place where one uses the free rank-eight module. The local dual when B is self-dual is M^# ⊗ B for the O-valued Hermitian dual M^#. For example, in a local O-basis of M, the Gram on copies of B is the reference Gram composed with the matrix of endomorphisms for the Hermitian form. Since B is self-dual, testing integrality is exactly testing that the entries preserve B. This also proves the dual assertion by changing coordinates and applies at the ramified center prime of Q.

At 17 on P choose an orthogonal splitting of the alternating form on N into a 17-scaled perfect block of dimension 2 and a perfect block of dimension 14. The parabolic order forces the lattice to have the form

    (ℤ₁₇² ⊗ X) ⊕ (ℤ₁₇¹⁴ ⊗ Y),        17X ⊂ Y ⊂ X.

The multiplicity space here is symplectic of dimension 2a. The perfect block forces Y self-dual and the other block forces X/Y to be a Lagrangian of dimension a in 17⁻¹Y/Y. Replacing X by Y gives a sublattice of index 17^(2a) of the tensor form. These local multiplicity lattices assemble into global right O-lattices. The norm theorem and diagonalization permit the use of the standard positive quaternionic space throughout.

In a mixture, take the intersections with the two rational summands before the replacement at 17. They are primitive orthogonal complements. Their finite discriminant forms are identified with opposite signs by the gluing, and are supported only at 3. The two radicals present separately in the group image annihilate the respective discriminant modules, by applying them to the projections of the unimodular lattice. Thus their common cardinality is 3^(16g), since the simple modules have 𝔽₃-dimension 16. On P there can be at most a copies of this simple, and on Q at most 2b by the ranks over the two local orders. The rank-32 intersection in either mixture requires g≥2. In fact Blichfeldt gives γ₃₂ ≤ (2/π)(17!)^(1/16), too small for minimum 10 and determinant at most 3¹⁶. Therefore only a=2, b=1, g=2 remains.

## Classes and the mixture

See quaternion-mass.md for the masses and conventions. In the remaining mixture the Q intersection has form three times a unimodular model, because its full dual quotient is elementary of rank 32. Its multiplicity lattice after removing this factor is principal of rank one. The mass is 1/12, and the reference order has exactly twelve norm-one units. They are the twelve vectors of minimum trace norm four, since the norm is totally positive of integral field norm and equality in the arithmetic-geometric mean forces it to be one. Thus this is the only class.

On P the multiplicity lattice M has M^#/M of dimension two over 𝔽₉ at 3. It is perfect elsewhere. Multiplying the induced Hermitian pairing by Π on the left and reducing gives a nondegenerate alternating pairing on this two-space. Indeed Π conjugates residue scalars by Frobenius and each diagonal value is central with valuation at least −1 in the division valuation, hence integral. Every one of the ten lines gives a unimodular extension. Conversely for a rank-two unimodular lattice its inverse images of isotropic lines modulo Π are precisely these sublattices. There are four such lines in the Hermitian plane over 𝔽₉. Counting incident pairs with reciprocal stabilizer weights gives mass (4/10)(1/288)=1/720. The model in Pnew2.json has that full weight. It is the inverse image of v+(1+i)w=0 over 𝔽₉, with ω reducing to 1 and J reducing to i. The checker verifies this description and the automorphism count.

For the 3-glue set E equal to a basis of the kernel of the 64-dimensional Gram G modulo 3. In coordinates (Eu/3,Fu/3) the map F must intertwine the two generator actions and satisfy

    Fᵀ H F = −Eᵀ G E / 3     modulo 3,

where H is the unimodular Q Gram before multiplying by three. The intertwiner space has dimension eight over 𝔽₃. The checker uses a cyclic vector and the relations on its translates to determine this space and tests all 3⁸ choices. The 720 compatible maps are in a single orbit already under the P multiplicity isometries. For the given map, mixedw.json specifies a vector of norm 6 after division by three. It belongs to the glue before adding any 17-extension, so this eliminates the mixture.

## Three copies of P

The principal rank-three mass is 13/72576. There are two models of weights 1/10368 and 1/12096. For the free lattice the three standard lines are exactly the lines spanned by norm-one vectors. Their permutations and the twelve units on each give order 10368. It contains the norm-6 vectors of P. The other lattice in Pnew3.json has no quaternionic vector of norm one. Its integrality is checked by pairing against all four order elements and its isometry group is computed with the trace form and the forms recording the right action. The tensor basis is verified by generating the lattice and checking the integral index.

Write G for this 96-dimensional tensor Gram, V for a basis of ker(G) ∩ ker(T−1) modulo 17. The discriminant at 17 is generated by (V,SV)/17, and

    B = Vᵀ G S V / 17    modulo 17

is nonsingular alternating. The choice of Lagrangian above is therefore a 3-space U in this six-space. The overlattice adds (VU,SVU)/17. There are (17+1)(17²+1)(17³+1) such spaces.

The file Pproof3.json supplies 24 vectors w with wᵀGw = 8·17² and residues in V. Each excludes every space U containing its projective point. Isometries commuting with S and T carry these to 53,046 of the 1,508,598 points. Of the remaining points there are 288 orbits under the given generators. For one representative l at a time, the Lagrangians through l correspond to the 5,220 Lagrangians in l-perp modulo l. In standard coordinates (x,y) on the resulting symplectic four-space, projection to x has dimension two, one or zero. These cases give 17³ symmetric graphs, 18·17 choices of a line and a scalar, and one vertical plane. This is lag4() in mixgeom.py.

The checker tests the 307 points of each lifted space. It skips spaces meeting a previously treated orbit, since an isometry carries that point to the earlier representative. Five remaining spaces need additional witnesses. For each, the checker verifies membership modulo 17 in the full span of VU and SVU and checks norm 8 by integer multiplication. Thus the three-copy P case is excluded.

## Three copies of Q

Here the principal mass is 237431/362880. The file Qframes.json contains 22 multiplicity lattices in the standard space. They were obtained with neighbors at the two places above 2. The completeness check is independent of connectivity. For each, verify_Q.py checks integrality of all Hermitian products, stability by the order and the volume. It counts the isometries by choosing three vectors whose orbits under an integral order basis span the rational 24-space. Any isometry sends them to vectors of the same norms. The script enumerates all vectors through the required norm, preserves the products against the eight order elements and retains the maps integral in lattice coordinates. These conditions suffice because the products on this rational basis are determined by adjunction. Conversely the basis spans, so each map is determined uniquely. The same test between models with equal invariants shows pairwise inequivalence. The 22 reciprocal orders sum to the stated mass.

For an explicit vector v in the order-three fixed lattice of Q the eight vectors obtained from the order basis have Gram 3H, with H even unimodular. Substituting v into the tensor construction thus exhibits three times the restricted trace form H on each multiplicity lattice. Fifteen of these forms have roots, giving norm 6 in the tensor. The other seven models all admit an involution on the multiplicity lattice with a 32-dimensional eigenspace on the tensor. This provided a small space in which to find a norm-8 vector. Membership and norm of those seven vectors are tested directly on Q³, using the integral tensor generators and their common denominator two. No claim about the exact minimum of any failed model is required.
