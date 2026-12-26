# Excluding four copies of the degree-21 rational orbit for PSL₂(8)

Suppose an integral 3-modular lattice L of rank 84 and squared minimum 16
admits an action of PSL₂(8) with multiplicities (0,0,4,0,0) in degrees
(1,7,21,8,27). The previous parity result makes L even. Inversion on the
seven translation eigenspaces gives an obstruction using only the base
group. [Rank-84 parity and involution proof](https://github.com/pav10/e-type/blob/606add8c23bb12fb3d305a0dd06bc071052ac277/research/rank84-rank96/lattice-certificates/proofs/two84.md)

## Seven blocks and inversion

Write F = 𝔽₈, with basis 1, a, a² and a³=a+1. Represent a field element by
the integer with its three coordinates as successive low bits. Write u_b
for translation by b, w for inversion, and P for the diagonal subgroup.
The seven nontrivial characters of the translations are indexed by
i ∈ F* with value (−1)^Tr(ib) at u_b. In each of the three complex
degree-seven representations in the orbit, every nontrivial translation
character occurs once, by the trace −1 on involutions.

Each corresponding rational eigenspace has dimension 12. Identify all
seven using transport by P, which acts regularly on their indices.
The trace of every nontrivial translation on L is −12, so the earlier
seven-block argument identifies each intersection with L as a copy of 2A,
where A is the Coxeter–Todd lattice of minimum 4 and determinant 3⁶.
The projection of L to any block lies in (1/2)A since pairings with 2A
are integral and A is unimodular at 2. At odd primes the translation
eigenspaces split integrally by averaging. [Rank-12 block proof](https://github.com/pav10/e-type/blob/606add8c23bb12fb3d305a0dd06bc071052ac277/research/rank84-rank96/lattice-certificates/proofs/cyclic-blocks84.md)

In these coordinates let the (i,j) block of w be H(ij)/4. It depends only
on ij since w inverts P. Each H(s) is self-adjoint since w is a self-adjoint
involution. Each H(s) preserves A by applying w to a vector of 2A supported
on one coordinate and using the projection bound.

Work first on one complex degree-seven constituent, with character χ.
On its translation character line i, the diagonal coefficient of w is
H(i²)/4, with H(i²) now a scalar. Projection onto this line gives

    H(i²) = (1/2) ∑_{b ∈ F} (−1)^Tr(ib) χ(w u_b).

For b=0 through 7 the orders of w u_b are 2,3,9,7,9,7,9,7.
At b=2 choose a primitive ninth root ζ with χ(w u₂)=−t, t=ζ+ζ⁻¹.
The character values at b=4,6 follow by squaring, since the matrix trace
is b and the trace determines the regular semisimple class. The three
order-nine values are −t, 2−t², −2+t+t². The other values are −1, 1, 0
at orders 2, 3, 7 respectively. These are the degree-seven characters
in the orbit of row 3 of the GAP table L2(8).

Using t³=3t−1, the seven coefficients H(i²) in order of i=1 through 7 are

    −1, −t, −1−t, 2−t², 1−t², −2+t+t², −3+t+t².

The same identities hold on all copies and their Galois conjugates.
Consequently T=−H(4) satisfies T³−3T+1=0 and all these equations hold
as operator identities with t replaced by T. In V=A/2A the cubic reduces
to x³+x+1, irreducible over 𝔽₂. Give V its F-vector space structure by
letting a act by T. The formulas then say

    H(i²) = i on V,     H(j) = j⁴ on V.

All scalar multiplications by F are self-adjoint for the nonsingular
binary bilinear form B on V induced by the Gram pairing of A.

## The three-block gluing condition

Use the line of indices 1,4,5 in F. Their sum is zero, and they are
precisely the nonzero indices of characters trivial on some fixed
nonidentity translation. Its rank-36 fixed lattice lies between (2A)³
and A³. By the earlier three-block argument, its reduction C in V³ is a
self-dual binary code of dimension 18. Write d(x) for the smallest norm
in a class x of V. For any nonzero word the three d-values must sum to
at least 16.

Here are details of the pair shortenings. Every projection of C is onto,
since its annihilator would give a word supported on a single coordinate,
whose norm could be at most 8. The kernel of each projection therefore has
dimension six and is a graph between six-dimensional subspaces in the
other coordinates. All their nonzero classes have minimum 8, so they are
totally singular for q(x)=(x,x)/2 modulo 2. Two such subspaces at the same
coordinate are orthogonal by self-duality, hence equal by maximality.
Write X_i for that common deep subspace at coordinate i.

Pair a lift of a codeword with w applied to a vector in the first copy
of 2A. Integrality, self-adjointness and nonsingularity of B give

    ∑_{i=1,4,5} λ_i x_i = 0 in V,     (λ₁,λ₄,λ₅)=(1,a,1+a).

The pair graphs imply W=λ_i X_i is independent of i. For x,y in W we have

    B(x, λ_i⁻² y) = B(λ_i⁻¹ x, λ_i⁻¹ y) = 0.

The three inverse squares are 1,7,2 in the bit encoding, a basis of F
over 𝔽₂. Thus B(W,FW)=0. Since W=X₁ is maximal totally singular,
FW=W. In particular every X_i equals W. The pair maps on W are now forced
by the equation above.

## Finite test

Choose hyperbolic coordinates (u,d) in V=W ⊕ W* with q(u,d)=d·u. Let g be
multiplication by a on W. Put G₁=I, G₄=g, G₅=I+g, where g³=g+I.
The pair graphs span the dimension-12 kernel of ∑ G_i u_i on W³.
Their orthogonal complement in V³ consists of words whose covectors are
G_iᵀ d for a common d. Since C is self-dual and its intersections with
W³ satisfy that same kernel relation, it consists precisely of

    (u_i,G_iᵀ d) for i=1,4,5,      ∑ G_i u_i = S d,

with S a symmetric binary matrix. Indeed projection to d has dimension six
by the kernel dimension, and the self-orthogonality equation on two words
is d·S d′ + d′·S d=0.

For each nonzero covector d define Y(d) to be the six u such that
the class (u,d) has minimum 4. If d·S d=1, choose minimum-4 classes in
the first two coordinates. The forced third class has q=1 and thus
minimum 6, producing total 14. Hence S must be alternating. To avoid
norm 12, every nonzero d must satisfy

    S d ∉ Y(d) + g Y(gᵀ d) + (I+g) Y((I+g)ᵀ d).

Each sumset lies in the 32-element hyperplane d⊥. The two deep-plane
orbits under known isometries of A have sizes 324 and 1,620. For each
representative we test every possible g. Fix a first vector v ≠ 0.
Choose gv and g²v consecutively outside the current binary span. This gives
62·60 choices and determines the action on a three-space. Let the next v
be the first binary vector outside this span. There are 48·32 choices of
its next two images. The cubic determines the remaining images. Conversely
each g with this irreducible cubic supplies exactly one chain of choices.

| Deep orbit | Choices of g | Some sumset fills d⊥ | Remaining g excluded by all alternating S | Survivors |
|---|---:|---:|---:|---:|
| 324 | 5,713,920 | 5,711,040 | 2,880 | 0 |
| 1,620 | 5,713,920 | 5,713,920 | 0 | 0 |

For the 2,880 cases without a full hyperplane, the checker filters the
2¹⁵ alternating matrices using the displayed condition over all nonzero d.
All possibilities fail. This proves the stated exclusion.

## Reproduction

Use Python 3 and C++17 with assertions enabled. The supplied incidence tables suffice to run the
Fourier calculation and exhaustive glue check.

    python3 -B walsh.py
    g++ -O3 -std=c++17 deep.cpp -o deep
    ./deep < deep.in

Run the full verification from this directory to regenerate both incidence
tables, check the deep-plane orbit covering, and run the independent
root-graph check. This requires NumPy and cypari2.

    bash verify.sh

Pass a Python interpreter as the first argument if those dependencies are
installed in a virtual environment. See the [root-graph proof](root-graph.md)
for the independent test.
