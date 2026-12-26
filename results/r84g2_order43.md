# Order 43 forces an isotypic module (rank-84 target)

L is an even 3-modular lattice of rank 84 with minimum 16 (det 3^42, 3L^# ⊆ L), G a finite group acting
faithfully on L, V = L ⊗ ℚ.  Inputs used, all from research/rank84-rank96/lattice-certificates/proofs:
prime orders of isometries are 2, 3, 7, 11, 43 only (prime-orders84.md); an involution ≠ ±I has smaller
eigenspace of dimension 36 or 38–42 (two84.md); an order-3 element has fixed dimension 0 or 22–48
(three84.md); order 7: fixed dimension 0 or 12; order 11: fixed dimension 4; order 43: fixed-point-free
(fixed-spaces.md).  Exact arithmetic: `python3 scripts/r84g2_order43_check.py`; character facts:
`gap -q gap/r84g2_order43.g` (output results/r84g2_order43_gap.txt).

**Theorem A.** If |G| is divisible by 43, then V is an isotypic ℚG-module (a multiple of one rational
irreducible).  Consequently every group of order divisible by 43 falls under the isotypic case
(screen84.md for the library tables, and the specific order-43 certificates), and **no non-isotypic
(“mixed”) action of a group of order divisible by 43 exists**.

[proved, modulo CFSG in Lemma S and Glauberman's correspondence in Step 4; both are standard citations.]

Throughout σ ∈ G has order 43, P = ⟨σ⟩.  V|P ≅ ℚ(ζ43)², i.e. V is a 2-dimensional ℚ(ζ43)-space.

## Step 1. Elements commuting with σ

Let g ∈ C_G(σ) have prime order p ≠ 43.  Every eigenspace of g is a ℚ(ζ43)-subspace, so the fixed
dimension of g is 0, 42 or 84.

* p = 2: g = ±I.  Otherwise V = V₊ ⊥ V₋ with dim 42 each; L₊ = L ∩ V₊, L₋ = L ∩ V₋ and
  L/(L₊ ⊥ L₋) is 2-elementary (2v = (v+gv) + (v−gv)), say of order 2^s, s ≤ 42.  Hence at 3 and at 43
  the lattice splits: det L₊ = 2^s 3^{k₊}, det L₋ = 2^s 3^{k₋}, k₊ + k₋ = 42.  The 3-part of L₊^#/L₊ is a
  finite ℤ[ζ43]-module and 3 is inert in ℚ(ζ43) (order of 3 mod 43 is 42), so k₊, k₋ ∈ {0, 42}; one of
  them is 0.  That part has rank 42, minimum ≥ 16 and determinant ≤ 2^42, so 16^42 ≤ γ₄₂^42 2^42,
  γ₄₂ ≥ 8, contradicting Blichfeldt (γ₄₂^42 ≤ (2/π)^42 (22!)² < 8^42, checked exactly with π > 3.14159).
* p = 3: fixed dimension 42 is impossible (the moving 42-space would be a ℚ[C₃ × C₄₃]-module without
  fixed vectors of either factor, whose constituents are ℚ(ζ129) of dimension 84).  So g is fixed-point
  free and V is a 1-dimensional ℚ(ζ129)-space: V is **irreducible** under ⟨σ, g⟩.
* p = 7: fixed dimension must be 0 (12 is not a multiple of 42); then V would contain ℚ(ζ301),
  dimension 252 > 84.  Impossible.
* p = 11: fixed dimension 4 is not 0, 42, 84.  Impossible.  (p = 5 and p ∉ {2,3,7,11,43} are excluded
  outright.)
* The Sylow 43-subgroup has order 43: for E ≅ C₄₃², summing fixed dimensions over its 44 subgroups of
  order 43 gives 84 + 43t, but all are 0.
* An element τ of order 4 in C_G(σ) has τ² = −I by the first item, so V is a ℚ(ζ172)-line: irreducible.

**Corollary 1.** If V is reducible as a ℚG-module, then C_G(P) = P × Z with Z ⊆ {±I}.

## Step 2. V restricted to N = N_G(P) is isotypic (V reducible)

N/C_N(P) embeds in Aut(P) ≅ C₄₂ and acts freely on the 42 nontrivial characters λ of P; so the inertia
group of λ is C_N(P) = P × Z.  By Clifford theory every complex irreducible constituent of V|N is
Ind_{PZ}^N(λ × μ) with λ ≠ 1 (σ is fixed-point-free) and μ = the scalar character of Z on V (−I acts as
−1).  These are all Galois conjugate, so V|N is a multiple of a single rational irreducible W_N, and
W_N|P ⊇ ℚ(ζ43) has dimension ≥ 42.

## Step 3. Shape of a non-isotypic V

Suppose V is not isotypic.  Each isotypic component restricts to N as a multiple of W_N, so has dimension
≥ 42: there are exactly two, V = V₁ ⊕ V₂, each an irreducible ℚG-module of dimension 42 with
V_i|P ≅ ℚ(ζ43) and V₁|N ≅ V₂|N ≅ W_N, V₁ ≇ V₂.

## Step 4. O_{43'} is tiny; G acts faithfully on V₁ and on V₂

Let X be the image of G in GL(V_i).  Since V_i ≅ ℚ(ζ43) as P-module, C_X(P) ⊆ μ(ℚ(ζ43)) = ±P.
Let O = O_{43'}(X).

* Components of O: P permutes them; 43 components would give a 3-part ≥ 3^43 (every nonabelian simple
  group with prime divisors in {2,3,7,11,43} has order divisible by 3: the only simple groups of order
  prime to 3 are Suzuki groups, of order divisible by 5), exceeding Minkowski's bound 3^30 for finite
  subgroups of GL₄₂(ℚ).  So P normalises every component Q; by Lemma S, 43 ∤ |Aut(Q/Z(Q))| (L2(43) has
  order divisible by 43 and is not in O), so P centralises Q, i.e. Q ⊆ C_X(P) ⊆ ±P — impossible.  Hence
  F*(O) = F(O).
* For a prime r let R = O_r(F(O)), normal in X.  The distinct irreducible constituents of V_i ⊗ ℂ
  restricted to R are at most 42, permuted by P, so each is P-invariant.  By Glauberman's correspondence
  (coprime action of the cyclic group P of prime order) P-invariant θ ∈ Irr(R) correspond bijectively to
  Irr(C_R(P)), with θ(1) ≡ ±θ*(1) (mod 43).  C_R(P) ⊆ R ∩ {±1}.  For r odd only θ = 1 is P-invariant,
  so R acts trivially: R = 1.  For r = 2 the second possible θ has θ(1) ≡ ±1 mod 43 and θ(1) a power
  of 2 at most 42, so θ(1) = 1 (2^k ≡ ±1 needs 7 | k).  Then R acts through P-invariant linear
  characters, which are trivial on [R, P]; so [R, P] = 1 and R = C_R(P) ⊆ {±1}.
* Thus F*(O) ⊆ {±1} and O ⊆ C_O(F*(O)) ⊆ F*(O) ⊆ {±1}.

Now let K₁ be the kernel of G on V₁.  It is a normal 43'-subgroup (σ acts faithfully on V₁), so its
image in GL(V₂) lies in O_{43'} ⊆ {±1}: K₁ ⊆ {I, diag(1, −1)}.  The involution diag(1, −1) commutes
with σ and is not ±I, contradicting Step 1.  So K₁ = 1, and likewise K₂ = 1: **G ≅ X**.

## Step 5. G is an extension of L2(43) or SL2(43) of index ≤ 2 over its centre

By Step 4 applied to G ≅ X, O_{43'}(G) ⊆ {±I}.  If O₄₃(G) ≠ 1 then P ⊴ G, G = N and V would be
isotypic by Step 2.  So F(G) ⊆ {±I}, and E(G) ≠ 1 (otherwise G ⊆ C_G(F*(G)) ⊆ F*(G) ⊆ {±I}).  As in
Step 4, P normalises each component Q and cannot centralise it, so 43 | |Aut(Q/Z(Q))| and Q/Z(Q) ≅ L2(43)
by Lemma S.  Conjugating σ we may take P ⊆ Q; any other component would centralise P, impossible.  So
F*(G) = Q·Z with Z ⊆ {±I}, C_G(Q) ⊆ C_G(P) ∩ C_G(Q) ⊆ Z, and G/(QZ) embeds in Out(L2(43)) ≅ C₂.
Q ≅ L2(43) or SL2(43) (Schur multiplier of L2(43) has order 2).

## Step 6. Characters (gap/r84g2_order43.g)

* Q ≅ SL2(43): its central involution is central in G, hence a scalar on each irreducible V_i, and
  −1 there because G acts faithfully on V_i.  GAP lists the rational irreducibles of SL2(43) of degree
  ≤ 42: only the trivial one and a 42-dimensional one on which the centre acts trivially (the faithful
  degree-42 characters have Schur index 2, or a larger field).  No faithful module of dimension 42
  exists.  Impossible.
* Q ≅ L2(43): the only rational module of dimension 42 without fixed vectors of σ is W, the irreducible
  with character χ₂₁ + χ̄₂₁ (Schur index 1, proved by the cyclic-subgroup gcd).  So V₁|Q ≅ V₂|Q ≅ W.  If
  G = QZ, then V₁ ≅ V₂ (Z acts by the same scalar).  If |G : QZ| = 2, an element t ∉ QZ induces the outer
  (diagonal) automorphism of L2(43), which interchanges the two classes of elements of order 43
  (conjugation by diag(r, 1), r a non-square mod 43, sends σ to σ^r), hence interchanges χ₂₁ and χ̄₂₁,
  whose values (−1 ± √−43)/2 on these classes differ.  Then V_i ⊗ ℂ = Ind_{QZ}^G(χ₂₁ × μ) for the scalar
  character μ of Z, independent of i, so V₁ ≅ V₂.  Contradiction in all cases.  ∎

## Lemma S (simple groups)

*A nonabelian simple group S whose order has prime divisors in {2,3,7,11,43} and with 43 | |Aut S| is
L2(43).*  Sketch (CFSG): alternating and sporadic groups of order prime to 5 do not exist (A_n, n ≥ 5,
and all 26 sporadic groups have order divisible by 5).  Let S be of Lie type over F_q, q = r^f.  If
43 ∤ |S| then 43 | |Out S| = d·f·g; g ∈ {1,2,3,6}; 43 | d forces 43 | q ± 1, so 43 | |S|; 43 | f gives a
Zsigmondy prime of r^{2f} − 1, which is ≡ 1 mod 2f ≥ 86, dividing |S|.  So 43 | |S|.
r = 43: for f ≥ 2 a Zsigmondy prime of 43^{2f} − 1 is outside {2,3,7,11} (these divide 43² − 1); for
f = 1 every group of Lie rank ≥ 2 has order divisible by Φ₃(43) = 3·631, Φ₄(43) = 2·5²·37 or
Φ₆(43) = 13·139.  So S = L2(43).  r = 11: q² − 1 is divisible by 11² − 1 = 120, so 5 | |S|.  r = 7: every group of Lie type of rank ≥ 2
in characteristic 7 has a 7-part ≥ q³ ≥ 7³, and for L2(7^f), 43 | 7^{2f} − 1 forces 3 | f (the order of 7
mod 43 is 6), again 7-part ≥ 7³; both are excluded since a Sylow 7-subgroup of G (hence of any section)
has order ≤ 49 (fixed-spaces.md).  r ∈ {2, 3}: groups whose order polynomial contains q⁴ − 1 (L_n, U_n
for n ≥ 4, B_n, C_n, D_n, ²D_n, F4, E6, ²E6, E7, E8, ²F4) have 5 | r⁴ − 1 | q⁴ − 1; ²B2(q) has
5 | q² + 1.  The rest (L2, L3, U3, G2, ³D4, ²G2) have orders built from Φ_k(q), k ∈ {1,2,3,6,12}, so
43 | |S| forces ord₄₃(r) | 12f, i.e. 7 | f (ord₄₃ 2 = 14, ord₄₃ 3 = 42).  Then q² − 1 (for ²G2: q − 1) is
divisible by 2¹⁴ − 1 = 3·43·127 resp. 3⁷ − 1 = 2·1093, a forbidden prime.  The arithmetic is checked in
scripts/r84g2_order43_check.py.

## Relation to other files

* The split C₄₃:C₃ action of research/rank84-rank96/r84-mixed/scope.md (quaternion search) is isotypic
  (V|C₄₃:C₃ = 2W), so it is not affected.  Corollary 1 is the "order-43 centralizer theorem" referred to
  there, in the reducible case; in the irreducible case C_G(P) may contain an element of order 3 or 4
  (the conductor-129/172 settings).
* Together with Steps 1–2: in any action of a group of order divisible by 43, the module V is m × W for
  one rational irreducible W of dimension 42 or 84.
