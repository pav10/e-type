# Restrictions on a hypothetical extremal even 3-modular lattice of rank 84

Let L be positive definite, even, integral and 3-modular of rank 84 with minimum squared norm 16. In particular det L = 3⁴², 3L* ⊂ L, and min L* = 16/3. The extremal theta series forces 119,421,161,244 vectors of norm 16. The following calculation excludes a collection of group actions. It does not prove nonexistence of L.

## Fixed-space preliminaries

For a prime q different from 2,3 let g be an automorphism of order q. Let F and Z be the intersections with L of its rational fixed and moving spaces, of dimensions a and b = r(q−1) respectively. Put [L : F ⊥ Z] = q^s. If X is either part, X' denotes the corresponding intersection with L*.

* The two projections of L modulo F and Z are isomorphic to L/(F ⊥ Z). The first lies in (1/q)F/F by averaging. The second lies in (g−1)⁻¹Z/Z, of order q^r. Thus 0 ≤ s ≤ min(a,r).
* The dual in the fixed space of the projection of L is F'. Hence det F · det F' = q^(2s). Away from q the two parts of L split integrally. At q, L and L* coincide locally. Consequently det F = q^s 3^k and det F' = q^s 3^(−k), where 0 ≤ k ≤ a. The analogous exponents for Z are s and 42−k, with 0 ≤ 42−k ≤ b. The discriminant groups at q are elementary, because the projected lattice at q equals the dual there. The 3-primary discriminant groups are elementary as subgroups of L*/L.
* The rational moving space is a module of rank r over Q(ζ_q) with the invariant form given by the trace of a Hermitian form. This follows from the trace pairing and the fact that the adjoint of g is its inverse. After rational diagonalization, its determinant has square class q^r since the field discriminant has absolute value q^(q−2) and the norm of each real diagonal entry in the full field is a square. Thus s ≡ r mod 2. The action on the 3-primary discriminant of Z factors through the reduction of Φ_q, whose irreducible factors all have degree ord_q(3). This degree divides 42−k. The determinant of the even lattice F is odd, so it is congruent to (−1)^(a/2) modulo 4 by the even unimodular 2-adic block decomposition.
* For a part of positive dimension d and 3-exponent j, the two Hermite inequalities imply

      16^d ≤ γ_d^d q^s min(3^j, 3^(d−j)).

  The second bound uses the rescaled lattice √3 X'. The script check_fixed.py applies these inequalities with rational bounds. It uses Blichfeldt's bound γ_d ≤ (2/π) Γ(2+d/2)^(2/d), the exact constants in dimensions 4, 6, 24 and the center-density upper bounds 0.06280 and 0.16504 in dimensions 12 and 18 from Cohn–Elkies, “New upper bounds on sphere packings I”, Table 3, rounded upward as in scripts/aut_types.py. Center density δ corresponds to γ = 4 δ^(2/d).

For q = 7 this leaves a = 0 or a = 12. In the latter case s = 12 or (s,k) = (10,6). For q = 11 only (a,s,k) = (4,4,2) remains. For q = 43 the action is fixed-point-free.

## The 7-part of the automorphism group has order at most 49

Consider a subgroup E ≅ C₇ × C₇. Over the rationals each nontrivial simple representation has dimension six and has one subgroup of order seven as its kernel. If the common fixed dimension is t, the sum of the fixed dimensions over the eight subgroups is 84 + 7t. If t > 0 all eight fixed spaces have dimension 12, which is impossible since 96−84 is not divisible by 7. Thus t = 0. Seven subgroups fix spaces of dimension 12 and one acts fixed-point-freely.

Each nonzero F for these subgroups therefore carries an action without fixed vectors of an element of order seven. If s = 12 then all inner products of F are divisible by 7, because its elementary discriminant at 7 has dimension 12. Its even norms are multiples of 14. A norm of 16 is impossible.

It remains to exclude the case (s,k) = (10,6) under this additional order-seven action. Here are the details of the finite calculation.

1. Put K = Q(ζ₇), R = Z[ζ₇], K⁺ its real cubic subfield and π = 1−ζ₇. The field discriminant has absolute value 7⁵. Minkowski's ideal-class bound gives less than 5, and there is no prime ideal of norm at most 4 (the residue degrees at 2 and 3 are 3 and 6). Thus R has class number one. The action makes F a free R-module of rank two. Write its bilinear form as Tr_{K/Q} h for a Hermitian form h.
2. At 7 the R-module F*/F has length 10 and is killed by π⁶. Its two elementary-divisor lengths must be (4,6) or (5,5). The subgroup for the scaled dual lattice √21 F* has lengths complementary to six, because its dual quotient is F/(21 F*) up to scale. Its 7-part has dimension two over F₇ and carries a nondegenerate symmetric discriminant form. The orthogonal group of a nonsingular binary form over F₇ has order 12 or 16. Thus an order-seven isometry acts trivially there. This forces lengths (1,1) on that side and (5,5) on F.
3. The different is (π⁵). Since the trace dual equals the Hermitian dual multiplied by the inverse different, the preceding step makes h unimodular locally at 7. At all other primes h is integral by trace integrality and self-duality of R under trace there. Its determinant δ is totally positive and satisfies N_{K/Q}(δ) = 3⁶ from the trace determinant. The prime 3 is inert, so δ/3 is a totally positive unit. Every totally positive real unit is a square. Indeed −1 and the conjugates of ζ₇+ζ₇⁻¹ realize all eight sign patterns (the latter have one positive and two negative signs), and the real units modulo squares have order eight by Dirichlet's theorem.
4. Blichfeldt's bound gives min F < 24. For a shortest vector x, the positive real integer a = h(x,x) has real trace ≤ 11 and norm at most (11/3)³ < 50. If x were a nonunit multiple of another element then that element would have Hermitian norm of real-field norm ≤ 7, since the smallest possible absolute norm of a nonunit in R is 7. In the real cubic field, 2 and 3 are inert, 5 has residue degree three, and 7 is totally ramified. The possible norms ≤ 7 are 1 and 7. Their positive generators up to unit squares are 1 and 2−ζ₇−ζ₇⁻¹, yielding trace lengths 6 and 14. This contradicts min F ≥ 16. Thus x is primitive.
5. Complete x to a basis. Multiplying the second basis vector by a real unit fixes the first and normalizes δ to 3. The Gram matrix is then

       [ a        b                   ]
       [ conj(b)  (3+b·conj(b)) / a   ].

   Up to unit squares, one may choose a single positive generator of each principal ideal appearing in the trace range. A generator of smaller trace would shorten the first vector and rules out that ideal. The second basis vector may be changed to choose b modulo aR.
6. The ring of integers of K⁺ has basis 1, u = ζ₇+ζ₇⁻¹, v = ζ₇²+ζ₇⁻². For a = x+y u+z v with trace T, the sum of the squared conjugates is T²/3 + (14/3)(y²+z²−yz), strictly less than T² when a is totally positive. Thus |y|, |z| ≤ 7 suffices. Testing the three positive elementary symmetric coefficients is exact since the three conjugates are real. The remaining real norms are 13, 27, 29, 41, with 3, 1, 3, 3 ideals respectively. For a = 3, the field R/3R forces b = 0. For prime norm p, the quotient is generated over F_p by 1 and ζ₇ and has dimension two, so b = u₀ + v₀ ζ₇ with 0 ≤ u₀,v₀ < p is exhaustive. Testing integrality of the other diagonal gives 253 cases.
7. The independent script check_seven.py reconstructs all these cases in ordinary Python integers and checks the explicit witnesses in seven-witnesses.json. It uses a·h((x,y),(x,y)) = |a x+b y|²+3|y|². The supplied trace lengths are 6 in one case, 12 in 42 cases and 14 in 210 cases. Every one is below 16.

This proves that **no nonidentity element of E fixes a minimal vector**. If a noncyclic 7-group acts, each element of order seven belongs to a C₇ × C₇. Indeed, take a central subgroup of order seven and use the theorem that an odd p-group with a unique subgroup of order p is cyclic. Thus a noncyclic Sylow 7-subgroup acts freely on the minimal shell. Its order divides 119,421,161,244, which is divisible by 49 but not 343. A cyclic subgroup of order 343 would require a constituent of dimension φ(343) = 294, also impossible.

## A fixed-space exclusion for the stalled SL₂(43) computation

Suppose that an order-eleven element is normalized by a quaternion group of order eight with central element acting as −I. By the preliminary calculation the fixed space F has rank four and determinant 11⁴ · 3². Its Gram matrix is divisible by 11, as at 7 above. Dividing by 11 gives an even integral form of determinant 9. Since γ₄ = √2, it contains a root of norm 2. The images of the root under 1, i, j, ij of the quaternion group are mutually orthogonal, because each noncentral element is skew-adjoint. They would generate a sublattice of determinant 16. The ratio 16/9 is not the square of an integer, a contradiction.

In the faithful SL₂(43) model, if r generates a nonsplit torus of order 44 then r⁴ has order eleven, and r¹¹ and a quaternionic inverter of r give the required normalizer. The script sl43.py checks the relations on the actual 84-dimensional space. This argument is independent of the 3-defect-zero obstruction already in results/aut_types84.md at commit 552d94b.
