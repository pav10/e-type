# An order-three fixed-space bound at rank 84

For a lattice L of the requested type let g have order 3 and F = L ∩ ker(g−1). Parity follows from two84.md. If its rank r is positive, then r=2k since the moving space has even dimension. Away from 3 the projection is integral and F is locally unimodular. Projecting L* onto the fixed space gives F*, by primitivity of F. Consequently

    3F* ⊂ L*,      9F* ⊂ F,      min(3F*) ≥ 16/3.

The lattice 3F* is even, by integrality and its localization at 2, so its minimum is at least 6. Write det F = 3^t, with 0 ≤ t ≤ 2r and t ≡ k mod 2 by reducing modulo 4 at 2. Its theta series has level dividing nine, weight k and character χ_{−3}^k.

Put A=η(z)³/η(3z) and B=η(9z)³/η(3z). Both have weight one and character χ_{−3} on Γ₀(9), with nonnegative orders at every cusp by the eta congruences and order formula. A^(k−j) B^j for 0 ≤ j ≤ k is a basis. The initial orders are j, and the valence bound is k since the index is twelve. Poisson summation and the eta inversion formula give the corresponding summands of the theta series of 3F* by the replacement

    A^(k−j) B^j  ↦  3^((t+k)/2−3j) A^j B^(k−j).

For each even r from 2 through 20, check_three84.py solves for the constant terms and the initial gaps through indices 7 and 2 for these two series. The equations are inconsistent or a further positive-index count through index 21 fails to be a nonnegative even integer. Thus the fixed space has dimension zero or at least 22.

There is also an upper bound of 48. Take the moving part Z of dimension d and determinant 3^u. The same argument with the moving projection gives 9Z* ⊂ Z and u ≡ d/2 mod 2. In addition, (1−g) Z* ⊂ L* because (1−g) kills the fixed space. On the moving space (1−g) multiplies squared norms by three, so 3Z* has minimum at least 16. Applying Blichfeldt to both Z and 3Z* gives

    16^d ≤ γ_d^d 3^min(u,2d−u) ≤ γ_d^d 3^(d−((d/2) mod 2)).

The checker verifies the strict opposite inequality for all even d from 2 to 34. This excludes fixed ranks above 48.
