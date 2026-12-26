# Mixed rational characters for PSL₂(8) and PSL₂(8).3

Assume the rank-84 integral 3-modular lattice of minimum 16, using squared lengths. This check leaves six possible rational characters for a faithful PSL₂(8) action and twelve for its extension by field automorphisms. Five of the six base cases and all twelve extended cases mix different rational constituents. These are necessary conditions. No lattice is constructed or inferred to exist.

## Scope and reproduction

The original gap/r84g_deg84.g uses one Galois orbit and a possible Schur index. The later lattice-lab/group_scan.g allows more multiplicities but still uses one orbit at a time. The 1,442-row certificate in proofs/screen84.md explicitly limits its scope. Here we allow arbitrary nonnegative combinations of all orbit sums for each of the two groups, including trivial summands. This covers every rational action, even without using Schur-index constraints. It can retain some combinations that are unrealizable over the rationals.

Run `python3 verify8.py` from this directory to check the arithmetic against table8.txt using only the standard library. To regenerate the table data with GAP and CTblLib use

    gap -A -T -q -r -x 4096 table8.g > new-table.txt
    python3 verify8.py new-table.txt

The calculation uses the prior rank-84 results in proofs/two84.md, three84.md, prime-orders84.md and cyclic-blocks84.md. Its inputs are the group character tables and the restrictions on fixed lattices from these proofs. The geometric arguments below explain the two extra local tests.

## Ordinary characters

Write S = PSL₂(8). In GAP table L2(8) write (t,r,s,d,k) for multiplicities of Galois orbit sums represented by rows (1,2,3,6,7), of degrees (1,7,21,8,27). The order of entries in the output follows this convention. The last orbit consists of three degree-nine characters. The degree-eight character is the augmentation representation on the projective line of nine points.

There are 227 degree-84 combinations and 226 are faithful. We test every prime-order class. An involution is −I or has fixed rank in [36,48] excluding 37 and 47. At order three the rank is zero or from 22 to 48. At order seven the rank is zero or twelve. Use (84+(p−1)χ(g))/p for the fixed rank at prime order p. Thirteen combinations pass. Every one has character zero at order seven, t+d=k and involution trace 8k−12.

Let P be a subgroup of order seven, conjugate to the diagonal torus. An involution y inverts P by interchanging the two torus-fixed points. For F=Lᴾ with the form divided by seven, write K for the resulting integral rank-12 lattice. The prior fixed-space results imply that K is even, has determinant 3⁶ and has elementary discriminant at three. Its minimum is at least 4 since 16/7>2. Also √3 K* has minimum at least 4 by applying the same argument to √3 L*. Indeed averaging splits integrally away from seven and the seven-part of the determinant disappears after rescaling. On K the trace of y is 8k−12 because every yp for p ∈ P is an involution.

## The rank-four eigenspace

For k=1,2 the involution on K has a smaller eigenspace of dimension four. This is the positive eigenspace for k=1 and the negative one for k=2. Denote its primitive intersection by M. Averaging at two bounds the exponent of its 2-primary discriminant group by two. At all odd primes the two eigenspaces split integrally. Thus det M = 2^u 3^v with 0≤u,v≤4, elementary discriminant at both primes, and u even by the alternating Gram matrix modulo two. The corresponding intersection in √3 K* has determinant 2^u 3^(4−v). Both minima are at least 4. Since γ₄⁴=4,

    4⁴ ≤ 4 · 2^u · 3^min(v,4−v).

This forces (u,v)=(4,2). Consequently M has all inner products even, and M with pairing divided by two is an integral rank-four lattice J of determinant 9, elementary discriminant and minimum at least 2.

## Test at three

The two 42-dimensional factors of L/3L are 3L*/3L and L/3L*. From the mod-3 table the full composition factors over the algebraic closure consist of k trivials, 12−4k copies of the degree-seven simple and k copies of each of three degree-nine simples permuted transitively by Frobenius. For each 42-dimensional factor use multiplicities (a,b,c) with c copies of each of the last three. Thus

    a + 7b + 27c = 42,      0 ≤ a,c ≤ k,      0 ≤ b ≤ 12−4k.

Taking P-fixed points and y-eigenspaces is exact in characteristic three. On the P-fixed part the dimension is a+b+3c, and the trace of y as a Brauer value is a−b+3c. These follow by averaging over P using that its six nonidentity elements meet the three order-seven classes twice each and the seven products yp are involutions. The resulting y dimensions are the same as on the corresponding semisimplification, since the operators have orders prime to three. The P-fixed parts of the two factors do indeed come from K because averaging is integral at three and rescaling by seven is a 3-adic unit.

For k=3 the 42-dimensional split is impossible. For k=1 the only options are (0,6,0) and (1,2,1). Their positive y dimensions are 0 and 4. But the smaller positive eigenspace M needs dimension 2 in each factor by v=2. This excludes all four k=1 cases. For k=2 both factors can have multiplicities (1,2,1).

## Test at two

First, J is even. Here is a short argument that uses its elementary discriminant. Choose a shortest primitive vector, then recursively choose a shortest vector in the projected lattice perpendicular to the vectors already chosen, and lift it. Primitivity is preserved at each step. The Hermite constants in dimensions four, three and two, raised to those dimensions, are 4, 2 and 4/3.

The first norm is 2 since 4·9 < 3⁴. The second projected norm is at most 9^(1/3), and the lift can add at most 1/2, so the second vector also has norm 2. The first plane is either A₁² or A₂. For A₁² the projected squared length bound is √3 and the covering radius squared is 1. For A₂ these bounds are 2 and 2/3. Thus the third lifted norm is also 2. A rank-three lattice with a basis of roots is A₁³, A₂ ⊥ A₁ or A₃. Its determinant must vanish modulo three because the full Gram matrix of J has rank two modulo three. This leaves A₂ ⊥ A₁ of determinant 6. The last projected norm is 9/6 and the lift adds at most 2/3+1/2, giving a fourth root. Hence J has an even basis Gram matrix in the sense of even diagonal.

Now suppose k=2 and d=1. At two the character idempotent for the degree-eight representation is integral since 8/|S|=1/63 and its values are integers. It splits off an orthogonal unimodular summand from L over ℤ₂. On a single copy every stable lattice is homothetic to the nine-point augmentation lattice. To see this, reduction of the augmentation module modulo two is irreducible. A nonzero invariant submodule has a nonzero fixed vector for the translation group of order eight, since a finite 2-group in characteristic two has this property. This fixed line is spanned by the sum of the eight finite points. Its translates span the augmentation space by taking differences. Scaling any stable lattice into the augmentation lattice with nonzero reduction and applying Nakayama now proves homothety.

The invariant pairing there is a unit multiple of the dot product after rescaling the coordinates, since the augmentation lattice has odd determinant 9 and its rational character is absolutely irreducible. Inside the augmentation lattice the difference of the two P-fixed points is fixed by P and negated by y. Its squared length is twice a 2-adic unit. Passing to K divides by seven and then to J divides by two. This produces a 2-adic unit as a norm in J, contradicting evenness. Both k=2 cases with d=1 are excluded.

## Remaining possibilities

The six base multiplicity vectors are

    (0,0,4,0,0), (0,3,3,0,0), (0,6,2,0,0),
    (0,2,0,2,2), (2,1,1,0,2), (2,4,0,0,2).

For L2(8).3 the orbit degrees in output order are (1,2,7,14,21,8,16,27). The checker verifies the restrictions with the GAP class fusion. Of 8,116 degree-84 combinations, 8,073 are faithful and 33 pass the prime tests. The four-dimensional and ternary split tests remove 14 of these. The seven cases with k=0 have trace −12 on all nonidentity translations in the elementary abelian subgroup of order eight. The order-three field automorphism normalizes that subgroup and acts nontrivially, so cyclic-blocks84.md excludes them. The twelve remaining vectors, listed in verify8.log, restrict to the last three base vectors. The exclusion by the field automorphism does not apply to the base group alone.
