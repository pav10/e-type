# The glue test for non-isotypic actions (rank-84 target)

L even 3-modular of rank 84, minimum 16; G finite acting on L (through G/ker); V = L ⊗ ℚ.

**Lemma G.** Let U ⊂ V be a proper nonzero G-invariant subspace which is a sum of isotypic components,
d = dim U, L_U = L ∩ U, L_{U⊥} = L ∩ U^⊥, and A = L/(L_U ⊥ L_{U⊥}) (the glue).  Then

  (i)  |A| ≥ (16/γ_d)^d · 3^{−⌊d/2⌋}, and the same with d replaced by 84 − d;
  (ii) |A| ≤ ∏_p p^{e_p c_p}, where p runs over the primes dividing |G/ker|,
       e_p = v_p( gcd( lcm_{χ ⊂ U} |G/ker|/χ(1), lcm_{χ ⊂ U⊥} |G/ker|/χ(1) ) )
       (χ running over the complex irreducible constituents), and
       c_p = Σ_φ φ(1) · min(mult of φ in U mod p, mult of φ in U^⊥ mod p)
       over the p-modular irreducible Brauer characters φ (or c_p = min(d, 84 − d) if the Brauer table is
       not available).

*Proof.* (i) Put M_U = L^# ∩ U = (π_U L)^#.  Then [L_U^# : M_U] = [π_U L : L_U] = |A|, and
M_U/L_U ↪ L^#/L ≅ 𝔽₃^42, say of order 3^t with t ≤ d.  So det L_U = |A| 3^t and
det(√3 M_U) = 3^d det L_U / 3^{2t} = |A| 3^{d−t}.  Both L_U ⊆ L and √3 M_U ⊆ √3 L^# ≅ L have minimum
≥ 16, so 16^d ≤ γ_d^d |A| 3^{min(t, d−t)}.  A ≅ π_{U⊥}L/L_{U⊥} as well, which gives the bound with 84 − d.
(ii) A ≅ π_U(L)/L_U ≅ π_{U⊥}(L)/L_{U⊥} as G-modules (the glue map is G-equivariant).  The central
idempotent e of U satisfies n·e ∈ ℤ[G/ker] for n = lcm |G/ker|/χ(1) over the components of U, so
n·π_U(L) ⊆ L_U, and similarly for U^⊥: the exponent of A divides the gcd.  For the p-part A_p, each layer
p^j A_p / p^{j+1} A_p is a quotient of A/pA, which is a quotient of π_U(L)/pπ_U(L) (composition factors:
the p-modular reduction of U) and of π_{U⊥}(L)/pπ_{U⊥}(L).  So each layer has order ≤ p^{c_p}, and
there are at most e_p layers.  ∎

γ_d: exact values for d ≤ 8 and d = 24, Blichfeldt γ_d ≤ (2/π) Γ(2 + d/2)^{2/d} otherwise (π > 3.14159
used, which makes the bound larger, i.e. safe).  The comparison in gap/r84g2_screen.g is done in floating
point with a margin of 10⁻⁶ in the natural logarithm; the excluded cases fail by at least a factor of 10
in practice (the logged decimal exponents show the gap).

Remarks.
* If c_p = 0 for all p the action splits orthogonally (L = L_U ⊥ L_{U⊥}); (i) then always fails for
  d ≤ 63 (and so for every proper U, using min(d, 84 − d)).
* Only sums of whole isotypic components are used (that is where the idempotent bound holds).
