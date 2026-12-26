# Split C₁₃:C₆ in rank 96, a sample of 704 flags

The calculation here constructs and eliminates a finite sample. The split C₁₃:C₆ family as a whole remains open in this calculation.

Let M have integral unimodular Gram matrix G of rank 16, with self-adjoint S satisfying S²=13I and (1+S)/2 integral. Thus S acts as √13, using the quadratic Gauss sum in ℚ(ζ₁₃). Use the six powers 1,ζ,…,ζ⁵ over ℚ(√13) for the cyclotomic extension. Before imposing congruences take coordinates (x₀,…,x₅) in M⁶. The block Gram g is

    gᵢᵢ = 6G,             gᵢⱼ = G(χ(j−i)S−I)/2     for i ≠ j,

where χ is the quadratic character modulo 13. This is the relative trace construction. The checker tests positivity, evenness and determinant 13⁴⁰ for the eleven models. It also constructs the actions of ζ and the Galois substitution ζ ↦ ζ⁴, of orders 13 and 6. The relative polynomial for ζ has the six quadratic-residue powers as roots.

Identify M/SM with an eight-space over 𝔽₁₃ by R, using a hyperbolic basis for the pairing H defined by RᵀHR=GS modulo 13. For j from 0 through 5 put Dⱼ = ∑ kʲ R xₖ with 0⁰=1. Use an isotropic flag V ⊂ W ⊂ U, where equality is allowed and U has dimension four. Impose

    D₀ = 0,    D₁ ∈ V,    D₂ ∈ W,    D₃ ∈ U,    D₄ ∈ Wᵖᵉʳᵖ,    D₅ ∈ Vᵖᵉʳᵖ.

Use the form g/13 on this sublattice. The Vandermonde matrix is invertible so these conditions have index 13²⁴, giving determinant one. To see integrality, double the pairing modulo 13. The constant part is minus the pairing of the two coordinate sums, which vanishes since both lie in SM. In the remaining part use χ(j−i)=(j−i)⁶. Terms involving the zeroth moments vanish, and the other terms pair complementary moments by H. Thus the restricted g is divisible by 13 and evenness is preserved.

The actions preserve the conditions. In the residue field the polynomial for ζ becomes (X−1)⁶ by total ramification. Thus one can evaluate moments of order less than six on any polynomial representative, by applying (X d/dX)ʲ and evaluating at 1. Multiplication by X adds lower moments to each moment, and the flag is nested. The substitution X ↦ X⁴ scales Dⱼ by 4ʲ.

The checker verifies 64 distinct flags on each of eleven models and tests a complete rank-96 basis and Gram for the first flag on each. Every flag has a short vector. The 406 witnesses fixed by an element of order three have norm 6. The remaining 298 are fixed by the involution. Of those, 63 have norm 4, 29 norm 6 and 206 norm 8. This procedure can exclude larger sets of flags with the same witness. In the order-three fixed space the only possibly nonzero moment is D₃, so a witness there applies to every refinement of U. In the involution fixed space only D₂ and D₄ can survive, so the witness applies for the same W independently of U and V.
