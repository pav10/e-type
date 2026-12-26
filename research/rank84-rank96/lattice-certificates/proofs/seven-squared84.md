# Seven Coxeter–Todd blocks and symmetries commuting with them

Let L be a rank-84 integral 3-modular lattice of minimum 16 and let E ≅ C₇ × C₇ act on L. The following two additional conditions are each impossible.

1. There is an order-three isometry commuting with E.
2. There is a 3-modular isometry P from L to √3 L* commuting with E.

A 3-modular isometry always exists, and by conjugacy of Sylow subgroups one can arrange for it to normalize E. The second condition asks for trivial action on E. The calculation leaves open other actions, and makes no exclusion of E alone.

## Blocks and orientations

Use fixed-spaces.md and prime-orders84.md. Among the eight order-seven subgroups of E, one acts freely on nonzero vectors and each other subgroup has a 12-dimensional fixed space. These give seven orthogonal blocks. The intersections with L are √7 A_i with A_i even of determinant 3⁶ and elementary discriminant. Both A_i and √3 A_i* have minimum at least 16/7, hence at least 4 by evenness. The level-three weight-six calculation of check_three84.py gives 756 vectors of norm four in each. This uses the basis of check_primes96.py with parameters p=3, k=s=6 and gaps through index 1. The identification argument of cyclic-blocks84.md gives A_i isometric to the Coxeter–Todd lattice A in inputs/ctchecks.json.

Each order-seven element of Aut(A) acts without fixed vectors. Indeed if its moving space had dimension six, the 3-exponent there would be zero or six by the residue degree of 3 mod 7. One of the two six-dimensional parts would then have determinant at most seven, by the projection index bound. This violates 4⁶ ≤ γ₆⁶ · 7 with γ₆⁶=64/3. A Sylow 7-subgroup has order seven, since an elementary abelian group of order 49 cannot act freely and a cyclic group of that order needs degree 42.

Choose a generator x of the subgroup acting freely on L, and y completing it to a basis of E. All order-seven elements in Aut(A) are conjugate to the matrix a used by the verifier. In fact Sylow conjugacy first gives a power of a. The checker then finds every intertwining isometry a ↦ a^j for j=1,…,6. To do so choose two norm-four vectors whose first six translates each give twelve independent vectors together. The possible images of the two vectors are among the 756 norm-four vectors. Check their pairings, then check the unique resulting rational map for integrality and isometry. There are 84 choices for each j. Thus after ordering the blocks we have

    x on block i = a,      y on block i = a^i,       i in 𝔽₇.

The seven exponents are distinct by the seven different kernels. The blocks use the Gram matrix G of A. The files also specify D, b commuting with a, where

    D² = −3I,   DA = 3A*,   b² = −I,   bD = −Db,   z = (D−I)/2 ∈ Aut(A).

Here z has order three. The identity for DA follows from D A* = A by the square relation. The checker verifies the centralizer consists of the 84 products b^i a^j z^k with 0 ≤ i < 4, 0 ≤ j < 7, 0 ≤ k < 3.

## The code

With all identifications made,

    √7 A⁷ ⊂ L ⊂ (1/√7) A⁷.

The upper inclusion follows by averaging over the kernel subgroup of order seven for each block. Put V=A/7A. The image C of √7 L modulo 7A⁷ is a self-dual code in V⁷. Indeed it is isotropic and the determinant gives dimension 42. There are no words with exactly one nonzero coordinate by the primitive block intersections. Thus every coordinate projection of C is onto V by self-duality.

On V set t = log(a), the truncated logarithm through degree five in a−I. We have (a−I)⁶=0 and a=exp(t) in characteristic seven. The two operators log(x), log(y) act by t and it in block i. They preserve C. Each copy of V is free of rank two over R=𝔽₇[t]/t⁶ as checked by the supplied bases.

If an isometry of order three centralizes E it preserves each block, with restriction in {1,z,z²}. The action is nontrivial on every block. For a direct proof, split C into eigenspaces. On an eigencomponent with nontrivial eigenvalue, choose a word whose leading value mod t in one block is nonzero. Applying t⁵ times a polynomial of degree at most five in i is allowed. If at most six blocks have nontrivial action, interpolation isolates a single nonzero block, impossible. By conjugating by b independently, make all restrictions z. The code then also admits D = 1+2z on all blocks.

For the second condition take P of 2-power order. Indeed P carries √3 L* back to L by duality, hence has finite even order and an odd power suffices. The restriction of T=√3 P to block i is D times an element of the centralizer above, since it takes A onto 3A*. The union of the centralizer and its coset under D/√3 is a finite group of order 168. Here D normalizes the centralizer since D commutes with a,z and anticommutes with b. The 2-power test for each of the 84 coset choices R₀ is (√3 R₀)^128=3^64 I. Exactly eight choices of √3 R₀ occur. Under the 84 isometries they form the conjugacy classes of D and Db. The map T preserves L locally at 7, so acts on C. We can use T_i = D or Db, both with square −3I.

## Two polynomial components

Both T_i have eigenvalues 2,−2 over 𝔽₇, each on a free rank-one R summand. The ordered bases Q for D and U for Db are supplied and checked explicitly. Their columns are

    v₊,v₋, tv₊,tv₋, …, t⁵v₊,t⁵v₋.

Both eigenlines are totally isotropic, and the pairing of (f,0) and (0,g) is the coefficient of t⁵ in f(−t)g(t). All of this is checked directly modulo seven. Let

    W = { ( ∑_{j=0}^5 t^j f_j(i) )_i  :  deg f_j ≤ j } ⊂ R⁷.

It has dimension 21. Products of two such words, with t negated in the first, have coefficient at t⁵ a polynomial of degree at most five in i. Its sum over 𝔽₇ vanishes. Hence W is its own annihilator for this pairing.

The positive eigencomponent C₊ contains d W for some tuple of units d_i in R. In fact, its projections are all onto, so there is a word d which is nonzero modulo t at each position. The seven proper hyperplanes of zeros cannot cover a space over 𝔽₇, by counting and their common zero. Multiply this word by the allowed operators t^j i^k for 0 ≤ k ≤ j. The negative component has dimension at least 21 for the same reason. Consequently

    C₊ = d(t) W,             C₋ = d(−t)⁻¹ W.

Use independent powers of a on the blocks to remove the linear coefficient of d_i after dividing off its constant. The available isometries z and −I remove the constant completely on blocks of type D. On blocks of type Db, −I suffices to put that constant in {1,2,3}. Thus we have four colors numbered 0 through 3, with 0 for Q and c>0 for U with constant c on the plus side and inverse constant on the minus side.

All witnesses below have t-order at least two in every coordinate. We only need the coefficients in

    d_i = constant × (1 + u_i t² + v_i t³ + O(t⁴)).

After removing the constants, the negative multiplier is 1 − u_i t² + v_i t³ modulo t⁴. Multiplication of W by a unit of its polynomial algebra does not change it. This allows adding arbitrary polynomials of degree at most two to u, and at most three to v, independently. Normalize u to vanish at 0,1,2 and v to vanish at 0,1,2,3. There are 7⁷=823,543 possibilities per coloring. Any witness works for all higher coefficients. Permuting i by an affine substitution preserves the description and the norms.

## Local and global witnesses

The files inputs/short7.txt.gz and inputs/support7.npz are checked by verify_local7.py with the small matrix routines of verify_7scalar.py. Each vector is given in the actual integral basis of A, with an optional power of a. The shift acts by exp(h t) for h in 𝔽₇. Norms are recomputed from G. In the chosen color basis with constants removed, write the shifted coordinates starting at t² as P₂,P₃,P₄,P₅, each with a plus and minus coordinate. With J=diag(1,−1) the membership tests are that

    P₂,     P₃,     P₄−u J P₂,     P₅−u J P₃−v P₂

are evaluations of polynomial pairs of degrees at most 2,3,4,5. This is equivalent to summing each against all monomials of degree at most 5 minus the corresponding degree bound and obtaining zero. The two directions follow from the finite-field power sums and the dimensions. Every witness has sum of block norms nonzero and below 112, so the glued vector has norm below 16.

First allow only support in the first five positions. The two remaining entries are zero, so only the five colors and three normalized residues u₃,u₄,v₄ matter. Of 4⁵·7³ possible local parameters, 206,418 have a supplied witness. To find these one can take leading coefficient (i−5)(i−6)w with w a fixed nonzero pair, then the next coefficient divisible by the same quadratic. The last two coefficient equations give the three residues by interpolation. Only the actual witnesses are needed for verification.

For each pair of omitted blocks use an affine substitution sending 5 and 6 to those blocks. Subtract the unique quadratic interpolating the first three u-values and the unique cubic interpolating the first four v-values. These are the indices computed in charts(). There are 460 orbits of colorings under the affine permutations of seven positions. Testing all 823,543 parameters for each leaves 15 colorings with any uncovered parameters. The checker then uses the supplied extra vectors with unrestricted support and affine changes stabilizing the coloring. All remaining parameters are covered. The two routines verify the vectors independently of how they were found.

For a separate construction of the witnesses when an order-three isometry centralizes E, run verify_7scalar.py. It uses seven84scalar.cpp to propose short words and checks every returned word and the coverage in Python. With all orientations aligned, 20,146 representatives have witnesses of norms 12 or 14. An optional --all-signs check also handles unaligned orientations of D, with 1,258,621 representatives over five choices of signs modulo affine changes and global reversal.
